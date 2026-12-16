/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.sequence.SparseCounts;

/** Prepares cell-type expression covariates for the feature-level fGWAS model. */
final class PhmExpression {
    private PhmExpression() {}
    static final Set<String> OPTIONS = Set.of("matrix","genes","cells","barcodes","tss","units","min-cells","target-total","out");
    static final String HELP = """
            phm prepare-expression --matrix GENES_BY_CELLS.mtx[.gz] --genes FEATURES.tsv[.gz]
              --cells CELL_GROUPS.tsv[.gz] --tss TSS.tsv[.gz] --units log-normalized|counts --out NEW
              Cell groups: cell_id, cell_type. Supply --barcodes for a separate matrix column order.
              TSS columns: feature, chrom, tss (1-based). Match the first field of the 10x features file.
              Defaults: --min-cells 200, counts normalized to the median nonzero library size before log1p.
              Use --target-total to override the counts target. Outputs features.tsv and tss.tsv.
            """;

    static void run(Map<String,String> opts, Path out, Map<String,Object> manifest, List<String> warnings) throws Exception {
        var matrix = PhmTables.input(opts, "matrix");
        var genes = PhmTables.input(opts, "genes");
        var cellFile = PhmTables.input(opts, "cells");
        var tss = PhmTables.input(opts, "tss");
        var barcodes = opts.containsKey("barcodes") ? PhmTables.input(opts, "barcodes") : null;
        String units = FollowupSupport.required(opts, "units");
        boolean counts = units.equals("counts");
        if (!counts && !units.equals("log-normalized")) throw new IOException("Specify --units counts or log-normalized");
        if (!counts && opts.containsKey("target-total")) throw new IOException("--target-total applies to counts");
        int minCells = FollowupSupport.integer(opts, "min-cells", 200, 1, Integer.MAX_VALUE);
        var cellLabels = new LinkedHashMap<String,String>();
        try (var groups = PhmTables.open(cellFile.path(), "cell_id", "cell_type")) {
            for (CSVRecord row : groups) {
                String id = PhmTables.field(row, "cell_id");
                String label = PhmTables.field(row, "cell_type");
                if (cellLabels.putIfAbsent(id, label) != null) throw new IOException("Duplicate cell ID " + id);
                if (label.equals("feature") || label.equals("baseline")) throw new IOException("Reserved cell-type label " + label);
            }
        }
        var labels = List.copyOf(new TreeSet<>(cellLabels.values()));
        if (labels.isEmpty()) throw new IOException("No annotated cells");
        var groupIndex = new HashMap<String,Integer>();
        for (int k = 0; k < labels.size(); k++) groupIndex.put(labels.get(k), k);
        Path tmp = Files.createTempDirectory(out, "expression-work-");
        try {
            Path order;
            if (barcodes == null) {
                order = tmp.resolve("barcodes.tsv");
                Files.write(order, cellLabels.keySet());
            } else order = barcodes.path();
            Path canonical = tmp.resolve("canonical");
            var info = SparseCounts.canonicalize(matrix.path(), genes.path(), order, canonical,
                    counts ? SparseCounts.Kind.RAW_UMI : SparseCounts.Kind.NONNEGATIVE_ESTIMATE, "Gene Expression", 250000);
            int cells = info.cells().size();
            if (cellLabels.size() != cells) throw new IOException("Cell groups and matrix barcodes differ in size");
            int[] cellGroup = new int[cells], sizes = new int[labels.size()];
            for (int c = 0; c < cells; c++) {
                String label = cellLabels.get(info.cells().get(c));
                if (label == null) throw new IOException("Missing group for barcode " + info.cells().get(c));
                cellGroup[c] = groupIndex.get(label);
                sizes[cellGroup[c]]++;
            }
            double[] totals = info.cellTotals();
            double target = 1;
            if (counts) {
                double[] positive = Arrays.stream(totals).filter(x -> x > 0).sorted().toArray();
                if (positive.length == 0) throw new IOException("No nonzero library totals");
                target = opts.containsKey("target-total") ? PhmTables.number(opts.get("target-total"), "target-total")
                        : positive[(positive.length - 1) / 2] / 2 + positive[positive.length / 2] / 2;
                if (target <= 0) throw new IOException("--target-total must be positive");
                manifest.put("normalization_target", target);
            }
            int nGenes = info.features().size();
            var positions = new HashMap<String,Integer>();
            for (int i = 0; i < nGenes; i++) positions.put(info.features().get(i).id(), i);
            int[] detected = new int[nGenes];
            double[][] sums = new double[nGenes][labels.size()];
            try (var r = Files.newBufferedReader(canonical.resolve("matrix.mtx"))) {
                String line;
                do { line = r.readLine(); } while (line != null && line.startsWith("%"));
                if (line == null) throw new IOException("Missing canonical sparse dimensions");
                while ((line = r.readLine()) != null) {
                    String[] v = line.split("\\s+");
                    int gene = Integer.parseInt(v[0]) - 1, cell = Integer.parseInt(v[1]) - 1;
                    double x = Double.parseDouble(v[2]);
                    if (x > 0) {
                        detected[gene]++;
                        sums[gene][cellGroup[cell]] += counts ? Math.log1p(x / totals[cell] * target) : x;
                    }
                }
            }
            var header = new ArrayList<String>();
            header.add("feature");
            header.addAll(labels);
            header.add("baseline");
            int written = 0, collisions = 0;
            var seenTss = new HashSet<Long>();
            try (var features = VariantScoreAnalysis.output(out, "features.tsv", header.toArray(String[]::new));
                 var sites = VariantScoreAnalysis.output(out, "tss.tsv", "feature", "chrom", "tss");
                 var audit = VariantScoreAnalysis.output(out, "selection.tsv", "feature", "detected_cells", "selection")) {
                for (var site : PhmTables.loci(tss.path())) {
                    Integer gene = positions.get(site.feature());
                    if (gene == null || detected[gene] < minCells) {
                        audit.printRecord(site.feature(), gene == null ? 0 : detected[gene], gene == null ? "absent" : "below-threshold");
                        continue;
                    }
                    long key = ((long) site.chrom() << 32) | site.tss();
                    if (!seenTss.add(key)) {
                        collisions++;
                        audit.printRecord(site.feature(), detected[gene], "duplicate-position");
                        continue;
                    }
                    Object[] row = new Object[header.size()];
                    row[0] = site.feature();
                    double baseline = 0;
                    for (int k = 0; k < labels.size(); k++) {
                        double mean = sums[gene][k] / sizes[k];
                        row[k + 1] = mean;
                        baseline += mean / labels.size();
                    }
                    row[row.length - 1] = baseline;
                    features.printRecord(row);
                    sites.printRecord(site.feature(), site.chrom(), site.tss());
                    audit.printRecord(site.feature(), detected[gene], "retained");
                    written++;
                }
            }
            try (var groups = VariantScoreAnalysis.output(out, "groups.tsv", "cell_type", "cells")) {
                for (int k = 0; k < labels.size(); k++) groups.printRecord(labels.get(k), sizes[k]);
            }
            if (written == 0) warnings.add("No gene passed detection and TSS matching. Check feature IDs, input units and --min-cells before fitting.");
            if (collisions > 0) warnings.add("Omitted " + collisions + " features sharing a retained chromosome and TSS. Review selection.tsv for the exact IDs.");
            manifest.put("cells", cells);
            manifest.put("input_genes", nGenes);
            manifest.put("selected_genes", written);
            manifest.put("cell_types", labels);
            manifest.put("min_cells", minCells);
            manifest.put("units", units);
        } finally { FollowupSupport.removeTree(tmp); }
        for (var pin : List.of(matrix, genes, cellFile, tss)) pin.check();
        if (barcodes != null) { barcodes.check(); manifest.put("barcodes_sha256", barcodes.sha256()); }
        manifest.put("matrix_sha256", matrix.sha256());
        manifest.put("genes_sha256", genes.sha256());
        manifest.put("cells_sha256", cellFile.sha256());
        manifest.put("tss_sha256", tss.sha256());
    }
}
