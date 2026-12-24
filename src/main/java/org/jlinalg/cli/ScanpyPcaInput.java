/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import org.apache.commons.csv.CSVFormat;

/** Map the Scanpy feature mask to expression order and transpose the selected rows to cell CSR. */
record ScanpyPcaInput(ScaterAssay assay, List<String> genes, int[] selected) {
    private static final CSVFormat TSV = CSVFormat.TDF.builder()
            .setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();

    private record Row(int source, double[] values, int[] cells) {}

    static ScanpyPcaInput read(Path matrix, Path genes, Path cells, Path mask, String maskColumn) throws Exception {
        var order = new LinkedHashMap<String,Integer>();
        try (var rows = AnalysisFileSupport.open(cells, TSV, "cell")) {
            for (var row : rows) {
                String cell = AnalysisFileSupport.field(row, "cell");
                if (order.putIfAbsent(cell, order.size()) != null) throw new IOException("Duplicate cell " + cell);
            }
        }
        int n = order.size();
        if (n < 2) throw new IOException("Supply at least two cells for PCA");

        var flags = mask(mask, maskColumn);
        var names = new ArrayList<String>();
        var kept = new ArrayList<Row>();
        int[] counts = new int[n];
        long[] entries = {0};
        ScanpyMarkerMatrix.read(matrix, genes, order, (gene, values, indices) -> {
            names.add(gene);
            if (flags != null) {
                Boolean include = flags.remove(gene);
                if (include == null && maskColumn != null)
                    throw new IllegalArgumentException("Missing flag in --mask for matrix gene " + gene);
                if (!Boolean.TRUE.equals(include)) return;
            }
            entries[0] += values.length;
            // The selected columns and their CSR transpose coexist during packing.
            if (entries[0] > Integer.MAX_VALUE - 8L || entries[0] * 24L > Runtime.getRuntime().maxMemory() * 0.8)
                throw new IllegalArgumentException("Selected PCA entries exceed available memory. "
                        + "Reduce the selection or increase the Java heap with -Xmx");
            for (int cell : indices) counts[cell]++;
            kept.add(new Row(names.size() - 1, values, indices));
        });
        if (flags != null && !flags.isEmpty())
            throw new IOException("Gene from --mask absent from matrix: " + flags.keySet().iterator().next());
        if (kept.isEmpty()) throw new IOException("No genes selected for PCA. Check --mask and --mask-column");

        int[] start = ScaterAssay.starts(counts);
        int[] next = start.clone();
        int[] index = new int[start[n]];
        double[] data = new double[start[n]];
        int[] selected = new int[kept.size()];
        double[] offset = new double[kept.size()];
        var features = new ArrayList<String>(kept.size());
        double total = 0, correction = 0;
        for (int j = 0; j < kept.size(); j++) {
            Row row = kept.get(j);
            selected[j] = row.source;
            String gene = names.get(row.source);
            features.add(gene);
            double[] x = row.values;
            // A fully observed column can be centered before multiplication. Using a nearby
            // origin preserves small differences when its expression has a large baseline.
            boolean dense = x.length == n;
            double origin = dense ? x[0] : 0;
            double sum = 0, error = 0;
            for (double v : x) {
                double delta = (v - origin) - error;
                double updated = sum + delta;
                error = (updated - sum) - delta;
                sum = updated;
            }
            double mean = sum / n;
            offset[j] = dense ? 0 : mean;
            double ss = dense ? 0 : mean * mean * (n - x.length);
            error = 0;
            for (int z = 0; z < x.length; z++) {
                int at = next[row.cells[z]]++;
                double centered = (x[z] - origin) - mean;
                index[at] = j;
                data[at] = dense ? centered : x[z];
                double delta = centered * centered - error;
                double updated = ss + delta;
                error = (updated - ss) - delta;
                ss = updated;
            }
            double increment = ss / (n - 1) - correction;
            double updated = total + increment;
            if (!Double.isFinite(updated))
                throw new IOException("Nonfinite PCA variance at " + gene + ". Rescale the expression matrix");
            correction = (updated - total) - increment;
            total = updated;
        }
        var assay = new ScaterAssay(List.copyOf(order.keySet()), List.copyOf(features),
                start, index, data, offset, total, 0);
        return new ScanpyPcaInput(assay, List.copyOf(names), selected);
    }

    private static Map<String,Boolean> mask(Path path, String column) throws IOException {
        if (path == null) {
            if (column != null) throw new IOException("Supply --mask with --mask-column");
            return null;
        }
        var flags = new LinkedHashMap<String,Boolean>();
        try (var rows = AnalysisFileSupport.open(path, TSV, "gene")) {
            var header = rows.getHeaderNames();
            if (column == null && header.size() != 1)
                throw new IOException("Supply a gene-only --mask roster or specify --mask-column for flags");
            if (column != null && (column.equals("gene") || !header.contains(column)))
                throw new IOException("Select a flag column in --mask other than gene: " + column);
            for (var row : rows) {
                String gene = AnalysisFileSupport.field(row, "gene");
                boolean value = column == null || (switch (AnalysisFileSupport.field(row, column).toLowerCase(Locale.ROOT)) {
                    case "true", "1" -> true;
                    case "false", "0" -> false;
                    default -> throw new IOException("Expected true, false, 1 or 0 in " + column + " for " + gene);
                });
                if (flags.putIfAbsent(gene, value) != null) throw new IOException("Duplicate gene in --mask: " + gene);
            }
        }
        if (flags.isEmpty()) throw new IOException("Supply at least one gene in --mask");
        return flags;
    }
}
