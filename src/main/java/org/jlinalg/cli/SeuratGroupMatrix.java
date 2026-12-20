/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;

/** One pass over dense TSV or column-ordered Matrix Market triplets. Implicit zeros count in group sizes. */
final class SeuratGroupMatrix {
    final List<String> genes = new ArrayList<>();
    final List<double[]> values = new ArrayList<>();
    final List<double[]> detected = new ArrayList<>();
    private final List<double[]> correction = new ArrayList<>();
    private final Map<String,Integer> requested = new LinkedHashMap<>();
    private final SeuratGrouping grouping;
    private final boolean dots, logarithmic, counts, aggregate;
    private boolean fractional;
    private long entries;

    SeuratGroupMatrix(SeuratGrouping grouping, String operation, String layer) {
        this.grouping = grouping;
        dots = operation.equals("dotplot");
        aggregate = operation.equals("aggregate");
        logarithmic = layer.equals("data");
        counts = layer.equals("counts");
    }

    void read(Pin matrix, Pin rowNames, Pin features, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        if (features != null) {
            for (String gene : geneNames(features)) {
                requested.put(gene, requested.size());
                allocate(gene);
            }
        }
        var seen = new HashSet<String>();
        if (rowNames == null) dense(matrix, seen);
        else sparse(matrix, rowNames, seen);
        if (seen.isEmpty()) throw new IOException("Supply at least one expression row");
        for (String gene : requested.keySet())
            if (!seen.contains(gene)) throw new IOException("Requested feature absent from input. Check " + gene);
        manifest.put("input_features", seen.size());
        manifest.put("reported_features", genes.size());
        manifest.put("nonzero_entries", entries);
        if (fractional)
            warnings.add("WARNING. Fractional counts detected. Values were retained. Confirm the intended assay before interpreting sums or applying thresholds.");
        for (int i = 0; i < genes.size(); i++) {
            for (int g = 0; g < grouping.sizes().length; g++) {
                if (!Double.isFinite(values.get(i)[g]))
                    throw new IOException("Overflow while summarizing " + genes.get(i) + ". Inspect the input scale");
                if (dots) {
                    double sum = values.get(i)[g];
                    int n = grouping.sizes()[g];
                    double mean = sum / n;
                    values.get(i)[g] = mean + (Math.fma(-mean, n, sum) + correction.get(i)[g]) / n;
                    detected.get(i)[g] /= grouping.sizes()[g];
                }
            }
        }
    }

    private static Set<String> geneNames(Pin file) throws IOException {
        var names = new LinkedHashSet<String>();
        try (var rows = SeuratGrouping.open(file.path(), "gene")) {
            for (var row : rows) {
                String gene = SeuratGrouping.label(AnalysisFileSupport.field(row, "gene"));
                if (!names.add(gene)) throw new IOException("Duplicate feature " + gene + " in " + file.path());
            }
        }
        if (names.isEmpty()) throw new IOException("Empty feature list in " + file.path());
        return names;
    }

    private int allocate(String gene) throws IOException {
        long bytes = (long) (genes.size() + 1) * grouping.sizes().length * (dots ? 32L : 8L);
        if (bytes > Runtime.getRuntime().maxMemory() / 2)
            throw new IOException("Grouped matrix exceeds half the Java heap. Reduce --features or raise -Xmx");
        genes.add(gene);
        values.add(new double[grouping.sizes().length]);
        if (dots) {
            detected.add(new double[grouping.sizes().length]);
            correction.add(new double[grouping.sizes().length]);
        }
        return genes.size() - 1;
    }

    private int index(String gene, Set<String> seen) throws IOException {
        if (!seen.add(gene)) throw new IOException("Duplicate matrix feature " + gene);
        return requested.isEmpty() ? allocate(gene) : requested.getOrDefault(gene, -1);
    }

    private void add(int row, int group, double x, long line) throws IOException {
        if (!Double.isFinite(x) || (counts && x < 0))
            throw new IOException("Invalid expression at line " + line + ". Require finite values and nonnegative counts");
        if (x == 0) return;
        entries++;
        if (counts && x != Math.rint(x)) fractional = true;
        if (row < 0 || group < 0) return;
        double v = logarithmic ? Math.expm1(x) : x;
        if (dots) {
            if (x > 0) detected.get(row)[group]++;
            // Keep repeated nonzero values constant even for unequal group sizes.
            // Naive accumulation can turn roundoff alone into a scaled color.
            double a = values.get(row)[group], t = a + v;
            correction.get(row)[group] += Math.abs(a) >= Math.abs(v) ? (a - t) + v : (v - t) + a;
        } else if (!aggregate) v *= 1.0 / grouping.sizes()[group];
        values.get(row)[group] += v;
    }

    private void dense(Pin matrix, Set<String> seen) throws IOException {
        try (var input = SeuratGrouping.open(matrix.path(), "gene")) {
            var header = input.getHeaderNames();
            int n = grouping.cells().size();
            if (!header.get(0).equals("gene") || header.size() != n + 1)
                throw new IOException("Start the matrix with gene and supply one column per metadata cell");
            var byCell = new HashMap<String,Integer>();
            for (int j = 0; j < n; j++) byCell.put(grouping.cells().get(j), grouping.assignment()[j]);
            int[] groups = new int[n];
            for (int j = 0; j < n; j++) {
                Integer g = byCell.get(header.get(j + 1));
                if (g == null) throw new IOException("Matrix and metadata cell IDs differ at column " + (j + 2));
                groups[j] = g;
            }
            for (var record : input) {
                String gene = SeuratGrouping.label(AnalysisFileSupport.field(record, "gene"));
                int row = index(gene, seen);
                try {
                    for (int j = 0; j < n; j++)
                        add(row, groups[j], Double.parseDouble(record.get(j + 1)), record.getRecordNumber() + 1);
                } catch (NumberFormatException ex) {
                    throw new IOException("Supply numeric expression values for " + gene);
                }
            }
        }
    }

    private void sparse(Pin matrix, Pin rowNames, Set<String> seen) throws IOException {
        var names = geneNames(rowNames);
        int[] selected = new int[names.size()];
        int i = 0;
        for (String gene : names) selected[i++] = index(gene, seen);
        try (var input = FollowupSupport.textReader(matrix.path())) {
            String header = input.readLine();
            if (header == null || !header.strip().matches("(?i)%%MatrixMarket\\s+matrix\\s+coordinate\\s+(integer|real)\\s+general"))
                throw new IOException("Supply Matrix Market coordinate integer or real general input");
            boolean integer = header.toLowerCase(Locale.ROOT).contains("integer");
            String line;
            long lineNo = 1, expected = -1, count = 0;
            int lastColumn = 0;
            int[] visited = new int[selected.length];
            while ((line = input.readLine()) != null) {
                lineNo++;
                if (line.isBlank() || line.startsWith("%")) continue;
                var fields = new StringTokenizer(line);
                if (fields.countTokens() != 3) throw new IOException("Expected three fields at matrix line " + lineNo);
                try {
                    int r = Integer.parseInt(fields.nextToken()), c = Integer.parseInt(fields.nextToken());
                    if (expected < 0) {
                        expected = Long.parseLong(fields.nextToken());
                        if (expected < 0 || r != selected.length || c != grouping.cells().size() || expected > (long) r * c)
                            throw new IOException("Matrix dimensions disagree with genes, metadata or entry count");
                        continue;
                    }
                    if (r < 1 || r > selected.length || c < 1 || c > grouping.cells().size())
                        throw new IOException("Out-of-range matrix coordinate at line " + lineNo);
                    if (c < lastColumn)
                        throw new IOException("Sort Matrix Market entries by column before reading. Check line " + lineNo);
                    if (visited[r - 1] == c)
                        throw new IOException("Duplicate matrix coordinate at line " + lineNo + ". Consolidate repeated entries first");
                    visited[r - 1] = lastColumn = c;
                    double value = Double.parseDouble(fields.nextToken());
                    if (integer && value != Math.rint(value))
                        throw new IOException("Fractional value under integer Matrix Market header at line " + lineNo);
                    add(selected[r - 1], grouping.assignment()[c - 1], value, lineNo);
                    count++;
                } catch (NumberFormatException ex) {
                    throw new IOException("Check numeric fields at matrix line " + lineNo);
                }
            }
            if (count != expected) throw new IOException("Matrix Market entry count differs from header. Restore complete input");
        }
    }
}
