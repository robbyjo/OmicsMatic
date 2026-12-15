/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.math.BigInteger;
import java.util.Arrays;
import java.util.BitSet;
import java.util.HashSet;
import org.apache.commons.math3.random.MersenneTwister;

/** milopy graph sampling and refinement on an existing Scanpy graph. */
final class MilopyGraph {
    private MilopyGraph() {}
    record Result(int[] sampled, int[] centers, double[] kthDistances, int[] offsets, int[] membership) {}

    static Result refine(MilopyMatrix graph, MilopyMatrix distances, double[][] x,
                         double prop, BigInteger seed, boolean single) {
        if (!Double.isFinite(prop) || prop < 0 || prop > 1) throw new IllegalArgumentException("--prop must be between 0 and 1");
        if (x.length == 0) throw new IllegalArgumentException("The embedding requires at least one cell");
        int[] selected = sample(x.length, (int) Math.rint(x.length * prop), seed);
        var refined = new BitSet(x.length);
        for (int start : selected) {
            int from = graph.offsets()[start], to = graph.offsets()[start + 1];
            if (to == from) throw new IllegalArgumentException("Sampled graph row " + (start + 1) + " has no neighbours. Check the supplied graph.");
            double[] median = new double[x[0].length];
            double[] scratch = new double[to - from];
            for (int d = 0; d < median.length; d++) {
                for (int j = from; j < to; j++) scratch[j - from] = x[graph.indices()[j]][d];
                Arrays.sort(scratch);
                int mid = scratch.length / 2;
                if ((scratch.length & 1) != 0) median[d] = scratch[mid];
                else if (single) median[d] = ((float) scratch[mid - 1] + (float) scratch[mid]) * 0.5f;
                else median[d] = (scratch[mid - 1] + scratch[mid]) * 0.5;
            }
            double medianNorm = dot(median, median);
            int nearest = graph.indices()[from];
            double best = Double.POSITIVE_INFINITY;
            for (int j = from; j < to; j++) {
                int candidate = graph.indices()[j];
                double[] row = x[candidate];
                // sklearn's Euclidean distance uses the dot-product identity and clips negative roundoff.
                double squared = Math.max(0, (-2 * dot(row, median) + dot(row, row)) + medianNorm);
                double distance = single ? (float) Math.sqrt((float) squared) : Math.sqrt(squared);
                if (!Double.isFinite(distance)) throw new IllegalArgumentException("Nonfinite refinement distance. Check coordinate precision and scale.");
                if (distance < best) {
                    best = distance;
                    nearest = candidate;
                }
            }
            refined.set(nearest);
        }
        int[] centers = refined.stream().toArray();
        int[] column = new int[x.length];
        Arrays.fill(column, -1);
        double[] kth = new double[centers.length];
        for (int n = 0; n < centers.length; n++) {
            int cell = centers[n];
            column[cell] = n;
            for (int j = distances.offsets()[cell]; j < distances.offsets()[cell + 1]; j++)
                kth[n] = Math.max(kth[n], distances.values()[j]);
        }
        // Original nhoods = connectivities[:, refined_vertices], including on directed graphs.
        int[] offsets = new int[x.length + 1];
        for (int i = 0; i < x.length; i++) {
            int count = 0;
            for (int j = graph.offsets()[i]; j < graph.offsets()[i + 1]; j++)
                if (column[graph.indices()[j]] >= 0) count++;
            offsets[i + 1] = Math.addExact(offsets[i], count);
        }
        int[] membership = new int[offsets[x.length]];
        int written = 0;
        for (int cell : graph.indices()) {
            int n = column[cell];
            if (n >= 0) membership[written++] = n;
        }
        return new Result(selected, centers, kth, offsets, membership);
    }

    private static double dot(double[] a, double[] b) {
        double value = 0;
        for (int d = 0; d < a.length; d++) value += a[d] * b[d];
        return value;
    }

    /** CPython random.sample(range(population), count), for an integer seed. */
    static int[] sample(int population, int count, BigInteger seed) {
        BigInteger magnitude = seed.abs();
        int[] key = new int[Math.max(1, (magnitude.bitLength() + 31) / 32)];
        for (int i = 0; i < key.length; i++) {
            key[i] = magnitude.intValue();
            magnitude = magnitude.shiftRight(32);
        }
        var random = new MersenneTwister(key);
        int[] selected = new int[count];
        long threshold = 21;
        if (count > 5) {
            long power = 1;
            while (power < 3L * count) power *= 4;
            threshold += power;
        }
        if (population <= threshold) {
            int[] pool = new int[population];
            Arrays.setAll(pool, i -> i);
            for (int i = 0; i < count; i++) {
                int index = below(random, population - i);
                selected[i] = pool[index];
                pool[index] = pool[population - i - 1];
            }
        } else {
            var seen = new HashSet<Integer>();
            for (int i = 0; i < count; i++) {
                int index;
                do { index = below(random, population); } while (!seen.add(index));
                selected[i] = index;
            }
        }
        Arrays.sort(selected);
        return selected;
    }

    private static int below(MersenneTwister random, int limit) {
        int shift = Integer.numberOfLeadingZeros(limit);
        int value;
        do { value = random.nextInt() >>> shift; } while (value >= limit);
        return value;
    }
}
