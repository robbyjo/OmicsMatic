/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.stats.Alternative;
import org.jlinalg.stats.CorrelationMethod;
import org.jlinalg.stats.StatisticalTests;

/** Per-gene spatial expression accuracy used in the original SpaGE leave-one-gene-out benchmarks. */
final class SpageEvaluate {
    private SpageEvaluate() {}

    static final String HELP = """
            evaluate --measured CELLS_BY_GENES.tsv[.gz] --predictions CELLS_BY_GENES.tsv[.gz] --out NEW
              Match spatial cells and predicted genes by exact IDs. Compute one Spearman correlation
              per gene over all cells, preserving ties and reporting undefined correlations as NA.
            """;

    private record Matrix(List<String> genes, Map<String, double[]> cells) {}

    private static Matrix read(Path file, List<String> requestedGenes) throws IOException {
        try (var reader = FollowupSupport.textReader(file);
             var parser = CSVFormat.TDF.parse(reader)) {
            var it = parser.iterator();
            if (!it.hasNext()) throw new IOException("Empty expression matrix: " + file);
            CSVRecord header = it.next();
            Map<String, Integer> columns = new LinkedHashMap<>();
            for (int i = 1; i < header.size(); i++) {
                String gene = header.get(i);
                if (gene.isBlank() || columns.put(gene, i) != null)
                    throw new IOException("Blank or repeated gene in " + file + ": " + gene);
            }
            if (columns.isEmpty()) throw new IOException("Expected cell IDs and at least one gene in " + file);
            var genes = requestedGenes == null ? List.copyOf(columns.keySet()) : requestedGenes;
            int[] selected = new int[genes.size()];
            for (int i = 0; i < selected.length; i++) {
                Integer index = columns.get(genes.get(i));
                if (index == null) throw new IOException("Predicted gene absent from measured matrix: " + genes.get(i));
                selected[i] = index;
            }
            Map<String, double[]> cells = new LinkedHashMap<>();
            while (it.hasNext()) {
                CSVRecord row = it.next();
                if (row.size() != header.size()) throw new IOException("Unexpected field count at row " + row.getRecordNumber() + " in " + file);
                String cell = row.get(0);
                if (cell.isBlank() || cells.containsKey(cell)) throw new IOException("Blank or duplicate cell ID in " + file + ": " + cell);
                // Reserve room for both matrices, row keys and the temporary ranks for one gene.
                if ((cells.size() + 1L) * (256L + 16L * genes.size()) > Runtime.getRuntime().maxMemory() / 2)
                    throw new IOException("Expression matrix exceeds the Java heap budget. Evaluate fewer gene columns per run or raise -Xmx.");
                double[] values = new double[selected.length];
                for (int i = 0; i < selected.length; i++) {
                    String value = row.get(selected[i]);
                    values[i] = NumbatTable.missing(value) ? Double.NaN : NumbatTable.numeric(value, genes.get(i), false);
                }
                cells.put(cell, values);
            }
            if (cells.isEmpty()) throw new IOException("No spatial cells in " + file);
            return new Matrix(genes, cells);
        }
    }

    static void run(Map<String, String> options, Path products, Map<String, Object> manifest, List<String> warnings) throws Exception {
        Matrix prediction = read(SpageCli.input(options, "predictions", manifest), null);
        Matrix measured = read(SpageCli.input(options, "measured", manifest), prediction.genes());
        if (!prediction.cells().keySet().equals(measured.cells().keySet()))
            throw new IOException("Measured and predicted matrices must contain the same spatial cell IDs. Align both to the same cells.");
        int n = prediction.cells().size();
        double[] observed = new double[n], predicted = new double[n];
        double[] finite = new double[prediction.genes().size()];
        int defined = 0;
        try (var genes = VariantScoreAnalysis.output(products, "gene-accuracy.tsv", "gene", "cells", "complete_pairs", "spearman", "status")) {
            for (int column = 0; column < prediction.genes().size(); column++) {
                int row = 0, complete = 0;
                for (var cell : prediction.cells().entrySet()) {
                    predicted[row] = cell.getValue()[column];
                    observed[row] = measured.cells().get(cell.getKey())[column];
                    if (Double.isFinite(observed[row]) && Double.isFinite(predicted[row])) complete++;
                    row++;
                }
                double rho = Double.NaN;
                String status;
                if (complete != n) status = "MISSING_VALUE";
                else if (n < 2) status = "INSUFFICIENT_CELLS";
                else if (constant(observed) || constant(predicted)) status = "CONSTANT";
                else {
                    // At n=2 the ranks still identify perfect agreement or disagreement; no t test exists.
                    rho = n == 2 ? ((observed[0] < observed[1]) == (predicted[0] < predicted[1]) ? 1.0 : -1.0)
                            : StatisticalTests.correlation(observed, predicted, CorrelationMethod.SPEARMAN,
                                    Alternative.TWO_SIDED, 0.95, false, false).estimates().get("rho");
                    status = "OK";
                    finite[defined++] = rho;
                }
                genes.printRecord(prediction.genes().get(column), n, complete, number(rho), status);
            }
        }
        Arrays.sort(finite, 0, defined);
        double median = defined == 0 ? Double.NaN : (finite[(defined - 1) / 2] + finite[defined / 2]) / 2.0;
        double mean = Arrays.stream(finite, 0, defined).average().orElse(Double.NaN);
        int total = prediction.genes().size();
        try (var summary = VariantScoreAnalysis.output(products, "summary.tsv", "cells", "genes", "defined_genes", "undefined_genes",
                "mean_spearman_defined", "median_spearman_defined", "median_spearman_all")) {
            summary.printRecord(n, total, defined, total-defined, number(mean), number(median), number(defined == total ? median : Double.NaN));
        }
        if (defined != total) warnings.add((total-defined) + " per-gene correlations are undefined. Inspect status and complete_pairs in gene-accuracy.tsv before interpreting the finite-gene summary.");
        manifest.put("spatial_cells", n);
        manifest.put("evaluated_genes", total);
        manifest.put("defined_genes", defined);
    }

    private static boolean constant(double[] values) {
        for (int i = 1; i < values.length; i++) if (values[i] != values[0]) return false;
        return true;
    }

    private static String number(double value) {
        return Double.isFinite(value) ? Double.toString(value) : "NA";
    }
}
