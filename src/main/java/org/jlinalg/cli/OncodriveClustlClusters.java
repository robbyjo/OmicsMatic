/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.TreeMap;

/** OncodriveCLUSTL 1.1.3, concatenated, region-restricted profile. All offsets are zero-based. */
final class OncodriveClustlClusters {
    private static final int RADIUS = 5, MERGE_WINDOW = 11;
    private static final double[] KERNEL = kernel();
    private static final int[] SINGLE_EXON = {0};

    private OncodriveClustlClusters() {}

    /** Inclusive trimmed bounds and original mutation row indices, including repeated positions. */
    record Cluster(int left, int peak, int right, int[] members, double score) {}

    static List<Cluster> find(int length, int[] positions) {
        return find(length, positions, SINGLE_EXON);
    }

    static List<Cluster> find(int length, int[] positions, int[] exonStarts) {
        if (length <= 0 || exonStarts.length == 0 || exonStarts[0] != 0)
            throw new IllegalArgumentException("Supply a positive length and exon starts beginning at zero");
        for (int i = 1; i < exonStarts.length; i++)
            if (exonStarts[i] <= exonStarts[i - 1] || exonStarts[i] >= length)
                throw new IllegalArgumentException("Exon starts must be strictly increasing offsets within the element");
        for (int pos : positions)
            if (pos < 0 || pos >= length) throw new IllegalArgumentException("Mutation offset outside the element");
        if (positions.length < 2) return List.of();

        var peaks = peaks(length, positions);
        var ordered = merge(peaks);
        var result = new ArrayList<Cluster>();
        int[] rows = new int[positions.length];
        for (Peak peak : ordered) {
            int count = 0, left = length, right = -1;
            for (int i = 0; i < positions.length; i++) {
                int pos = positions[i];
                if (pos < peak.left || pos > peak.right) continue;
                rows[count++] = i;
                left = Math.min(left, pos);
                right = Math.max(right, pos);
            }
            if (count < 2) continue;
            double score = score(positions, rows, count, peak.offset, exonStarts);
            result.add(new Cluster(left, peak.offset, right, Arrays.copyOf(rows, count), score));
        }
        return result;
    }

    private static double[] kernel() {
        double[] values = new double[2 * RADIUS + 1];
        double sum = 0;
        for (int i = 0; i < values.length; i++) {
            double x = (i - RADIUS) / (RADIUS + 1.0);
            double weight = 1 - x * x;
            values[i] = weight * weight;
            sum += values[i];
        }
        for (int i = 0; i < values.length; i++) values[i] /= sum;
        return values;
    }

    private record Extremum(int offset, double height, boolean maximum) {}

    private static final class Peak {
        final int offset;
        final double height;
        int left, right;
        boolean retained = true;

        Peak(Extremum maximum, int left, int right) {
            offset = maximum.offset;
            height = maximum.height;
            this.left = left;
            this.right = right;
        }
    }

    private static List<Peak> peaks(int length, int[] positions) {
        // A long run of zeros can only contribute extrema at its two edges. Keep one
        // flanking zero on each side of each kernel, so sparse elements cost O(mutations) space.
        int flank = RADIUS + 1;
        long capacity = (2L * flank + 1) * positions.length;
        int[] offsets = null;
        int size = length;
        if (capacity < length) {
            offsets = new int[(int) capacity];
            size = 0;
            int[] sorted = positions.clone();
            Arrays.sort(sorted);
            for (int pos : sorted) {
                int from = Math.max(pos - flank, size == 0 ? 0 : offsets[size - 1] + 1);
                int to = pos + Math.min(flank, length - 1 - pos);
                for (int i = from; i <= to; i++) offsets[size++] = i;
            }
        }

        double[] density = new double[size];
        // Accumulate in source order. Combining coincident rows first can change exact peak ties.
        for (int pos : positions) {
            int center = offsets == null ? pos : Arrays.binarySearch(offsets, 0, size, pos);
            int from = Math.max(-RADIUS, -center), to = Math.min(RADIUS, size - 1 - center);
            for (int i = from; i <= to; i++) density[center + i] += KERNEL[RADIUS + i];
        }

        var turns = new ArrayList<Extremum>();
        for (int i = 0; i < size; i++) {
            double y = density[i];
            double left = i == 0 ? y : density[i - 1], right = i == size - 1 ? y : density[i + 1];
            boolean maximum = y >= left && y >= right, minimum = y <= left && y <= right;
            if (maximum != minimum) turns.add(new Extremum(offsets == null ? i : offsets[i], y, maximum));
        }

        var peaks = new ArrayList<Peak>();
        for (int i = 0; i < turns.size(); i++) {
            var top = turns.get(i);
            if (!top.maximum) continue;
            // At either clipped end the available neighbor bounds the peak even on a plateau.
            // At interior peaks a neighboring maximum instead leaves that margin at the peak.
            int left = top.offset, right = top.offset;
            if (i > 0 && (i == turns.size() - 1 || !turns.get(i - 1).maximum))
                left = turns.get(i - 1).offset;
            if (i + 1 < turns.size() && (i == 0 || !turns.get(i + 1).maximum))
                right = turns.get(i + 1).offset;
            peaks.add(new Peak(top, left, right));
        }
        return peaks;
    }

    private static List<Peak> merge(List<Peak> peaks) {
        if (peaks.size() < 2) return peaks;
        var candidates = new TreeMap<Integer,Peak>();
        for (var peak : peaks) candidates.put(peak.offset, peak);
        var deferred = new ArrayList<Peak>();
        boolean changed;
        do {
            changed = false;
            for (var peak : peaks) {
                if (!peak.retained) continue;
                // Search from the current right margin (not the peak) through margin + 11.
                var match = candidates.ceilingEntry(Math.max(peak.offset + 1, peak.right));
                if (match == null || match.getKey() - peak.right > MERGE_WINDOW) {
                    if (peak.offset == peak.right) candidates.remove(peak.offset);
                    continue;
                }
                var next = match.getValue();
                changed = true;
                if (peak.height > next.height || (peak.height == next.height && peak.offset + 1 == next.offset)) {
                    peak.right = next.right;
                    next.retained = false;
                    candidates.remove(next.offset);
                } else {
                    if (peak.height < next.height) next.left = peak.left;
                    else deferred.add(peak);
                    peak.retained = false;
                    candidates.remove(peak.offset);
                }
            }
        } while (changed);
        // In 1.1.3 nonadjacent ties reappear after the other clusters, in encounter order.
        var result = new ArrayList<Peak>();
        for (var peak : peaks) if (peak.retained) result.add(peak);
        result.addAll(deferred);
        return result;
    }

    private static double score(int[] positions, int[] rows, int count, int peak, int[] starts) {
        var frequencies = new LinkedHashMap<Integer,Integer>();
        for (int i = 0; i < count; i++) frequencies.merge(positions[rows[i]], 1, Integer::sum);
        double total = 0;
        for (var entry : frequencies.entrySet()) {
            int distance = distance(entry.getKey(), peak, starts);
            double percent = (entry.getValue() / (double) positions.length) * 100;
            total += percent / Math.pow(Math.sqrt(2), distance);
        }
        return total * count;
    }

    private static int distance(int a, int b, int[] starts) {
        int left = Math.min(a, b), right = Math.max(a, b);
        if (starts.length == 1) return right - left;
        int i = exon(left, starts), j = exon(right, starts);
        if (i == j) return right - left;
        // Upstream counts only the two boundary exons when scoring across exon junctions.
        return (starts[i + 1] - left) + (right - starts[j]);
    }

    private static int exon(int position, int[] starts) {
        int index = Arrays.binarySearch(starts, position);
        return index < 0 ? -index - 2 : index;
    }
}
