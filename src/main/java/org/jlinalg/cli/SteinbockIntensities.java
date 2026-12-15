/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import java.util.HashMap;
import java.util.Locale;

/** Per-label reductions over row-major pixel values, following scipy.ndimage measurements. */
final class SteinbockIntensities {
    enum Aggregate { MEAN, SUM, MIN, MAX, MEDIAN, STD, VAR;
        static Aggregate parse(String name) {
            try { return valueOf(name.toUpperCase(Locale.ROOT)); }
            catch (IllegalArgumentException ex) { throw new IllegalArgumentException("Use mean, sum, min, max, median, std or var for --aggregate"); }
        }
    }
    private final long[] objects;
    private final int[] offsets;
    private final int[] pixels;
    private final int planeSize;

    SteinbockIntensities(int[] mask) {
        planeSize = mask.length;
        long max = 0;
        for (int id : mask) max = Math.max(max, Integer.toUnsignedLong(id));
        // Background never enters a reduction. Use compact storage for sparse uint32 labels.
        int[] dense = max <= 65535 ? new int[(int)max + 1] : null;
        var sparse = new HashMap<Integer,Integer>();
        for (int id : mask) {
            if (id == 0) continue;
            if (dense != null) dense[id]++;
            else sparse.merge(id, 1, Integer::sum);
        }
        if (dense != null) {
            objects = java.util.stream.IntStream.range(1, dense.length).filter(id -> dense[id] > 0).asLongStream().toArray();
        } else {
            objects = sparse.keySet().stream().mapToLong(Integer::toUnsignedLong).sorted().toArray();
        }
        offsets = new int[objects.length + 1];
        for (int i = 0; i < objects.length; i++) {
            int id = (int)objects[i];
            int count = dense != null ? dense[id] : sparse.get(id);
            offsets[i + 1] = offsets[i] + count;
            if (dense != null) dense[id] = i;
            else sparse.put(id, i);
        }
        pixels = new int[offsets[objects.length]];
        int[] write = offsets.clone();
        for (int i = 0; i < mask.length; i++) {
            int id = mask[i];
            if (id != 0) pixels[write[dense != null ? dense[id] : sparse.get(id)]++] = i;
        }
    }

    long[] objects() { return objects.clone(); }

    double[] measure(double[] plane, Aggregate aggregate, boolean singlePrecision) {
        if (plane.length != planeSize) throw new IllegalArgumentException("Image and mask have different pixel counts");
        double[] result = new double[objects.length];
        for (int i = 0; i < result.length; i++) {
            int start = offsets[i], end = offsets[i + 1], n = end - start;
            if (aggregate == Aggregate.MEDIAN) {
                double[] values = new double[n];
                for (int j = 0; j < n; j++) values[j] = plane[pixels[start + j]];
                Arrays.sort(values);
                double a = values[(n - 1) / 2], b = values[n / 2];
                result[i] = singlePrecision ? ((float)a + (float)b) / 2.f : (a + b) / 2;
            } else if (aggregate == Aggregate.MIN || aggregate == Aggregate.MAX) {
                double value = plane[pixels[start]];
                for (int j = start + 1; j < end; j++) {
                    double other = plane[pixels[j]];
                    // NumPy sorts NaN after finite values in ndimage's indexed selector.
                    int comparison = Double.compare(other, value);
                    if ((aggregate == Aggregate.MIN && comparison < 0) || (aggregate == Aggregate.MAX && comparison > 0)) value = other;
                }
                result[i] = value;
            } else {
                double sum = 0;
                for (int j = start; j < end; j++) sum += plane[pixels[j]];
                if (aggregate == Aggregate.SUM) result[i] = sum;
                else if (aggregate == Aggregate.MEAN) result[i] = sum / n;
                else {
                    double mean = sum / n, squared = 0;
                    for (int j = start; j < end; j++) {
                        double delta = plane[pixels[j]] - mean;
                        squared += delta * delta;
                    }
                    double variance = squared / n;
                    result[i] = aggregate == Aggregate.STD ? Math.sqrt(variance) : variance;
                }
            }
        }
        return result;
    }
}
