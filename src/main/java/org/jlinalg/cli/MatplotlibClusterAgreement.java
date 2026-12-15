/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.MathContext;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Pairwise adjusted Rand indices for partitions of the same observations. */
final class MatplotlibClusterAgreement {
    static final Set<String> OPTIONS = Set.of("input", "out", "id");
    static final String HELP = """
            matplotlib cluster-agreement --input PARTITIONS.tsv[.gz] --out NEW [--id CELL_COLUMN]
              Use one row per cell, with a unique ID in the first or named column and one
              categorical assignment per remaining column. Every cell needs every assignment.
              agreement.tsv contains x, y and value for the complete adjusted Rand matrix.
              Use render-original --kind heatmap to draw it. Negative scores are retained.
            """;

    private MatplotlibClusterAgreement() {}

    static void run(Map<String, String> options, Path dir, Map<String, Object> manifest,
                    List<String> warnings) throws IOException {
        var pin = AnalysisFileSupport.input(options, "input");
        Path input = pin.path();
        List<int[]> assignments = new ArrayList<>();
        List<String> partitions;
        String id;
        int[] categoryCounts;
        try (var table = IntogenTables.open(input, List.of())) {
            List<String> headers = table.getHeaderNames();
            if (headers.size() < 2) throw new IOException("Supply a cell ID column and at least one partition.");
            id = options.getOrDefault("id", headers.get(0));
            int idColumn = headers.indexOf(id);
            if (idColumn < 0) throw new IOException("Cell ID column is absent: " + id);
            partitions = new ArrayList<>(headers);
            partitions.remove(idColumn);
            var codes = new ArrayList<Map<String, Integer>>(partitions.size());
            for (String partition : partitions) codes.add(new HashMap<>());
            var ids = new HashSet<String>();
            for (var row : table) {
                if (!row.isConsistent()) throw new IOException("Check the field count at record " + row.getRecordNumber());
                String cell = row.get(idColumn);
                if (cell.isBlank() || !ids.add(cell)) throw new IOException("Supply a unique nonblank cell ID at record " + row.getRecordNumber());
                int[] labels = new int[partitions.size()];
                for (int j = 0; j < labels.length; j++) {
                    String label = row.get(j < idColumn ? j : j + 1);
                    if (label.isBlank()) throw new IOException("Supply a cluster assignment for " + cell + " in " + partitions.get(j));
                    var labelsForPartition = codes.get(j);
                    labels[j] = labelsForPartition.computeIfAbsent(label, key -> labelsForPartition.size());
                }
                assignments.add(labels);
            }
            categoryCounts = codes.stream().mapToInt(Map::size).toArray();
        }
        if (assignments.size() < 2) {
            warnings.add("Fewer than two cells were supplied. Every comparison equals 1 by the adjusted Rand convention.");
        }
        int k = partitions.size();
        long[] sameClusterPairs = new long[k];
        double[][] scores = new double[k][k];
        for (int i = 0; i < k; i++) {
            int[] counts = new int[categoryCounts[i]];
            for (int[] row : assignments) sameClusterPairs[i] += counts[row[i]]++;
            scores[i][i] = 1.0;
        }
        long n = assignments.size();
        long totalPairs = n * (n - 1) / 2;
        for (int i = 0; i < k; i++) {
            for (int j = i + 1; j < k; j++) {
                var jointCounts = new HashMap<Long, Integer>();
                long jointPairs = 0;
                for (int[] row : assignments) {
                    long key = ((long) row[i] << 32) | (row[j] & 0xffffffffL);
                    int size = jointCounts.merge(key, 1, Integer::sum);
                    jointPairs += size - 1;
                }
                scores[i][j] = scores[j][i] = adjustedRand(totalPairs, sameClusterPairs[i], sameClusterPairs[j], jointPairs);
            }
        }
        try (var output = VariantScoreAnalysis.output(dir, "agreement.tsv", "x", "y", "value")) {
            for (int y = 0; y < k; y++) {
                for (int x = 0; x < k; x++) output.printRecord(partitions.get(x), partitions.get(y), scores[y][x]);
            }
        }
        pin.check();
        manifest.put("input_sha256", pin.sha256());
        manifest.put("cell_id_column", id);
        manifest.put("cells", n);
        manifest.put("partitions", partitions);
        manifest.put("unordered_cell_pairs", totalPairs);
    }

    static double adjustedRand(long totalPairs, long leftPairs, long rightPairs, long jointPairs) {
        // The pair counts fit in long, but their products need up to 123 bits.
        BigInteger total = BigInteger.valueOf(totalPairs);
        BigInteger twiceProduct = BigInteger.valueOf(leftPairs).multiply(BigInteger.valueOf(rightPairs)).shiftLeft(1);
        BigInteger denominator = total.multiply(BigInteger.valueOf(leftPairs + rightPairs)).subtract(twiceProduct);
        if (denominator.signum() == 0) return 1.0;
        BigInteger numerator = total.multiply(BigInteger.valueOf(jointPairs)).shiftLeft(1).subtract(twiceProduct);
        return new BigDecimal(numerator).divide(new BigDecimal(denominator), MathContext.DECIMAL128).doubleValue();
    }
}
