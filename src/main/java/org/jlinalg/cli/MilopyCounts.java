package org.jlinalg.cli;

import org.jlinalg.genetics.PopsOrder;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeSet;

/** Sparse membership aggregation and graph-weighted FDR used by milopy. */
final class MilopyCounts {
    private MilopyCounts() {}

    /** Counts are in row-major CSR order, with one row per supplied neighbourhood. */
    record Result(List<String> samples, int[] rowOffsets, int[] sampleIndices, long[] counts) {}

    static Result count(int neighborhoods, int[] cellOffsets, int[] neighborhoodIndices,
                        List<String> samples, List<String> sampleLevels) {
        return count(neighborhoods, cellOffsets, neighborhoodIndices, null, samples, sampleLevels);
    }

    static Result count(int neighborhoods, int[] cellOffsets, int[] neighborhoodIndices,
                        int[] membershipValues, List<String> samples, List<String> sampleLevels) {
        if (neighborhoods < 0 || neighborhoods == Integer.MAX_VALUE || cellOffsets == null
                || neighborhoodIndices == null || samples == null || cellOffsets.length - 1 != samples.size()
                || cellOffsets[0] != 0 || cellOffsets[samples.size()] != neighborhoodIndices.length
                || (membershipValues != null && membershipValues.length != neighborhoodIndices.length)) {
            throw new IllegalArgumentException("Invalid cell-by-neighbourhood CSR dimensions");
        }
        List<String> levels;
        if (sampleLevels == null) {
            // pandas.get_dummies on strings orders labels by Unicode code point.
            TreeSet<String> sorted = new TreeSet<>(MilopyCounts::compareLabels);
            for (String sample : samples) {
                if (sample != null) sorted.add(sample);
            }
            levels = List.copyOf(sorted);
        } else {
            if (sampleLevels.stream().anyMatch(java.util.Objects::isNull)) {
                throw new IllegalArgumentException("A categorical sample level cannot be missing");
            }
            levels = List.copyOf(sampleLevels);
        }
        Map<String, Integer> bySample = new HashMap<>();
        for (int i = 0; i < levels.size(); i++) {
            if (bySample.put(levels.get(i), i) != null) {
                throw new IllegalArgumentException("Duplicate sample level: " + levels.get(i));
            }
        }

        int[] sampleIds = new int[samples.size()];
        int[] edgesByRow = new int[neighborhoods + 1];
        for (int c = 0; c < samples.size(); c++) {
            String sample = samples.get(c);
            int id = bySample.getOrDefault(sample, -1);
            if (sample != null && id < 0) {
                throw new IllegalArgumentException("Unknown sample level: " + sample);
            }
            sampleIds[c] = id;
            if (cellOffsets[c + 1] < cellOffsets[c] || cellOffsets[c + 1] > neighborhoodIndices.length) {
                throw new IllegalArgumentException("Invalid membership row offsets at cell " + c);
            }
            for (int e = cellOffsets[c]; e < cellOffsets[c + 1]; e++) {
                int row = neighborhoodIndices[e];
                int value = membershipValues == null ? 1 : membershipValues[e];
                if (row < 0 || row >= neighborhoods || value < 0) {
                    throw new IllegalArgumentException("Invalid neighbourhood index or negative membership at cell " + c);
                }
                if (id >= 0 && value != 0) edgesByRow[row + 1]++;
            }
        }
        for (int r = 0; r < neighborhoods; r++) edgesByRow[r + 1] += edgesByRow[r];

        // Pack the nonnegative sample index and membership into one sortable primitive entry.
        long[] entries = new long[edgesByRow[neighborhoods]];
        int[] next = edgesByRow.clone();
        for (int c = 0; c < samples.size(); c++) {
            int id = sampleIds[c];
            if (id < 0) continue;
            for (int e = cellOffsets[c]; e < cellOffsets[c + 1]; e++) {
                int value = membershipValues == null ? 1 : membershipValues[e];
                if (value != 0) {
                    entries[next[neighborhoodIndices[e]]++] = ((long) id << 32) | value;
                }
            }
        }

        int[] rowOffsets = new int[neighborhoods + 1];
        for (int r = 0; r < neighborhoods; r++) {
            int begin = edgesByRow[r], end = edgesByRow[r + 1];
            Arrays.sort(entries, begin, end);
            int total = rowOffsets[r];
            for (int i = begin; i < end; i++) {
                if (i == begin || entries[i] >>> 32 != entries[i - 1] >>> 32) total++;
            }
            rowOffsets[r + 1] = total;
        }
        int[] indices = new int[rowOffsets[neighborhoods]];
        long[] counts = new long[indices.length];
        for (int r = 0; r < neighborhoods; r++) {
            int written = rowOffsets[r];
            for (int i = edgesByRow[r]; i < edgesByRow[r + 1]; i++) {
                int id = (int) (entries[i] >>> 32);
                if (i == edgesByRow[r] || id != indices[written - 1]) indices[written++] = id;
                counts[written - 1] += (int) entries[i];
            }
        }
        return new Result(levels, rowOffsets, indices, counts);
    }

    private static int compareLabels(String a, String b) {
        int ai = 0, bi = 0;
        while (ai < a.length() && bi < b.length()) {
            int ac = a.codePointAt(ai), bc = b.codePointAt(bi);
            if (ac != bc) return Integer.compare(ac, bc);
            ai += Character.charCount(ac);
            bi += Character.charCount(bc);
        }
        return Integer.compare(a.length() - ai, b.length() - bi);
    }

    static double[] spatialFdr(String edition, double[] pValues, double[] kthDistances) {
        if (!"0.0.999".equals(edition) && !"0.1.1".equals(edition)) {
            throw new IllegalArgumentException("milopy edition must be 0.0.999 or 0.1.1");
        }
        if (pValues == null || kthDistances == null || pValues.length != kthDistances.length) {
            throw new IllegalArgumentException("P values and kth distances must have matching lengths");
        }
        double[] adjusted = new double[pValues.length];
        Arrays.fill(adjusted, Double.NaN);
        int tested = 0;
        for (int i = 0; i < pValues.length; i++) {
            if (Double.isNaN(pValues[i])) continue;
            if (pValues[i] < 0 || pValues[i] > 1 || kthDistances[i] < 0) {
                throw new IllegalArgumentException("Expected a p value in [0, 1] and a nonnegative kth distance");
            }
            tested++;
        }
        int[] order = PopsOrder.argsort(pValues);
        double[] weights = new double[tested];
        double total = 0;
        for (int i = 0; i < tested; i++) {
            weights[i] = weight(kthDistances[order[i]]);
            total += weights[i];
        }
        double cumulative = 0;
        for (int i = 0; i < tested; i++) {
            int row = order[i];
            cumulative += weights[i];
            adjusted[row] = (total * pValues[row]) / cumulative;
        }
        double minimum = Double.POSITIVE_INFINITY;
        for (int i = tested - 1; i >= 0; i--) {
            int row = order[i];
            if (Double.isNaN(adjusted[row])) {
                // Legacy NumPy list clipping converted NaN to one; later pandas clipping retains it.
                if ("0.0.999".equals(edition)) adjusted[row] = 1;
            } else {
                minimum = Math.min(minimum, adjusted[row]);
                adjusted[row] = Math.min(1.0, minimum);
            }
        }
        return adjusted;
    }

    private static double weight(double distance) {
        double inverse = 1.0 / distance;
        return Double.isInfinite(inverse) ? 0.0 : inverse;
    }

    /** Tied zero P values may place a different zero-weight row first under SIMD sorting. */
    static boolean hasBackendSensitiveTies(double[] pValues, double[] kthDistances) {
        boolean zeroWeight = false, positiveWeight = false;
        double total = 0;
        for (int i = 0; i < pValues.length; i++) {
            if (Double.isNaN(pValues[i])) continue;
            double w = weight(kthDistances[i]);
            total += w;
            if (pValues[i] == 0) {
                if (w == 0) zeroWeight = true;
                else if (w > 0) positiveWeight = true;
            }
        }
        return Double.isFinite(total) && zeroWeight && positiveWeight;
    }
}
