/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.differential;

import java.util.ArrayList;
import java.util.TreeMap;
import java.util.List;
import java.util.Map;

/** A single exchangeable correlation shared by all independent subject blocks. */
public final class LimmaBlock {
    private final int samples, largest;
    private final double rho;
    private final int[][] groups;

    /** Group labels follow design row order. Samples in a group need not be adjacent. */
    public LimmaBlock(String[] labels, double correlation) {
        if (labels == null || labels.length == 0)
            throw new IllegalArgumentException("Supply one block identifier per sample");
        samples = labels.length;
        Map<String,List<Integer>> map = new TreeMap<>();
        int max = 0;
        for (int i = 0; i < samples; i++) {
            String label = labels[i];
            if (label == null || label.isBlank() || !label.equals(label.strip()))
                throw new IllegalArgumentException("Supply a nonblank, unpadded block label at sample " + (i + 1));
            var group = map.computeIfAbsent(label, key -> new ArrayList<>());
            group.add(i);
            max = Math.max(max, group.size());
        }
        largest = max;
        double lower = -1.0 / Math.max(1, largest - 1);
        if (!(correlation > lower && correlation < 1))
            throw new IllegalArgumentException("For maximum block size " + largest
                    + ", correlation must be strictly between " + lower + " and 1");
        rho = correlation;
        groups = map.values().stream().map(rows -> rows.stream().mapToInt(i -> i).toArray()).toArray(int[][]::new);
    }

    public int samples() { return samples; }
    public int blocks() { return groups.length; }
    public int maxSize() { return largest; }
    public double correlation() { return rho; }

    double[] indicator(int group) {
        double[] z = new double[samples];
        for (int i : groups[group]) z[i] = 1;
        return z;
    }

    // Apply the inverse triangular factor without constructing an n by n covariance.
    // Given k previous values, their raw sum determines the conditional mean.
    void whiten(double[] y) {
        if (y.length != samples) throw new IllegalArgumentException("Match block labels to design rows");
        if (rho == 0) return;
        for (int[] group : groups) {
            double sum = y[group[0]];
            for (int k = 1; k < group.length; k++) {
                int i = group[k];
                double original = y[i];
                double denominator = Math.fma(k - 1, rho, 1);
                double variance = (1 - rho) * Math.fma(k, rho, 1) / denominator;
                y[i] = (original - rho * sum / denominator) / Math.sqrt(variance);
                sum += original;
            }
        }
    }

    void whiten(double[][] x) {
        if (x.length != samples) throw new IllegalArgumentException("Match block labels to design rows");
        if (rho == 0) return;
        double[] column = new double[samples];
        for (int j = 0; j < x[0].length; j++) {
            for (int i = 0; i < samples; i++) column[i] = x[i][j];
            whiten(column);
            for (int i = 0; i < samples; i++) x[i][j] = column[i];
        }
    }
}
