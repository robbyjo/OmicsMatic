/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;

/** A chromosome-local symmetric-upper Cooler map and its distance expectations. */
final class PeakachuContact {
    final int bins;
    final int[] offset;
    final int[] columns;
    final double[] counts;
    final double[] weights;

    PeakachuContact(int bins, ScHiClusterCooler.Pixels pixels, double[] weights) throws IOException {
        this.bins = bins;
        this.weights = weights;
        columns = pixels.columns();
        counts = pixels.counts();
        offset = new int[bins + 1];
        for (int i = 0; i < counts.length; i++) {
            int row = pixels.rows()[i];
            int col = columns[i];
            if (row > col || (i > 0 && pixels.rows()[i-1] == row && columns[i-1] == col))
                throw new IOException("Use unique, symmetric-upper Cooler contacts");
            if (counts[i] != Math.rint(counts[i]))
                throw new IOException("Candidate Poisson screening requires integral raw counts");
            offset[row + 1]++;
        }
        for (int i = 1; i <= bins; i++) offset[i] += offset[i-1];
        if (weights != null) {
            for (double w : weights) {
                if (!Double.isNaN(w) && (!Double.isFinite(w) || w <= 0))
                    throw new IOException("Use positive multiplicative weights or NaN for masked bins");
            }
        }
    }

    double signal(int x, int y, double raw) {
        return weights == null ? raw : raw * (weights[x] * weights[y]);
    }

    double at(int x, int y) {
        int row = Math.min(x,y);
        int col = Math.max(x,y);
        int i = Arrays.binarySearch(columns, offset[row], offset[row+1], col);
        if (i < 0) return 0;
        double value = signal(row, col, counts[i]);
        return Double.isFinite(value) ? value : 0;
    }

    double[] expected(int maximum) throws IOException {
        double[] sum = new double[maximum + 1];
        boolean[] valid = new boolean[bins];
        for (int row = 0; row < bins; row++) {
            for (int i = offset[row]; i < offset[row + 1]; i++) {
                int col = columns[i];
                double value = signal(row, col, counts[i]);
                if (!(value > 0) || !Double.isFinite(value)) continue;
                valid[row] = true;
                valid[col] = true;
                int separation = col - row;
                if (separation <= maximum) sum[separation] += value;
            }
        }
        double[] means = new double[sum.length];
        for (int d = 0; d < sum.length; d++) {
            if (sum[d] == 0) continue;
            int n = 0;
            for (int i = 0; i < bins - d; i++) if (valid[i] && valid[i+d]) n++;
            if (n > 10) means[d] = sum[d] / n;
        }
        return isotonic(means);
    }

    /** Equal distance weights, linear interpolation, and clipped tails as in sklearn. */
    static double[] isotonic(double[] values) throws IOException {
        int[] positions = new int[values.length];
        int[] sizes = new int[values.length];
        double[] means = new double[values.length];
        int observations = 0;
        int blocks = 0;
        for (int i = 0; i < values.length; i++) {
            if (!(values[i] > 0)) continue;
            positions[observations++] = i;
            means[blocks] = values[i];
            sizes[blocks++] = 1;
            while (blocks > 1 && means[blocks-2] < means[blocks-1]) {
                int a = blocks - 2, b = blocks - 1;
                int n = sizes[a] + sizes[b];
                means[a] = (means[a] * sizes[a] + means[b] * sizes[b]) / n;
                sizes[a] = n;
                blocks--;
            }
        }
        if (observations == 0)
            throw new IOException("No positive distance mean from more than ten valid bin pairs; use a larger contact region");
        double[] result = new double[values.length];
        int cursor = 0;
        for (int b = 0; b < blocks; b++) {
            for (int k = 0; k < sizes[b]; k++) {
                int x = positions[cursor];
                if (cursor == 0) Arrays.fill(result, 0, x + 1, means[b]);
                else {
                    int previous = positions[cursor-1];
                    for (int j = previous + 1; j < x; j++)
                        result[j] = result[previous] + (means[b] - result[previous]) * (j-previous) / (x-previous);
                    result[x] = means[b];
                }
                cursor++;
            }
        }
        Arrays.fill(result, positions[cursor-1], result.length, means[blocks-1]);
        return result;
    }
}
