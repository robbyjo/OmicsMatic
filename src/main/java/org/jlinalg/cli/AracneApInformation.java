/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import java.util.Comparator;

/** Rank-based adaptive partitions for a single unresampled expression profile pair. */
final class AracneApInformation {
    private static final double CHI_SQUARE_95_DF3 = 7.815;
    private final int[] samples;
    private final int[] scratch;

    AracneApInformation(int count) {
        samples = new int[count];
        scratch = new int[count];
    }

    static int[] ranks(String gene, double[] expression) throws IOException {
        Integer[] order = new Integer[expression.length];
        for (int i = 0; i < expression.length; i++) {
            if (!Double.isFinite(expression[i])) {
                throw new IOException("Gene " + gene + " has missing or infinite expression. Supply finite values for the same samples in every row.");
            }
            order[i] = i;
        }
        Arrays.sort(order, Comparator.comparingDouble((Integer i) -> expression[i]).reversed());
        int[] result = new int[order.length];
        for (int i = 0; i < order.length; i++) {
            if (i > 0 && expression[order[i]] == expression[order[i - 1]]) {
                throw new IOException("Tied expression in gene " + gene + ". Supply a tie-free panel and record any excluded genes, or use infer-original with a configured academic runtime and a seed.");
            }
            result[order[i]] = i + 1;
        }
        return result;
    }

    double mutualInformation(int[] x, int[] y) {
        int n = samples.length;
        // A deeper quadrant may have used this array as its output buffer for the previous pair.
        for (int i = 0; i < n; i++) samples[i] = i;
        return partition(x, y, samples, scratch, 0, n, 1, n, 1, n, true);
    }

    private double partition(int[] x, int[] y, int[] ids, int[] buffer, int start, int end,
                             int xLow, int xHigh, int yLow, int yHigh, boolean initial) {
        int count = end - start;
        if (count == 0) return 0;
        if ((!initial && count < 3) || xHigh == xLow || yHigh == yLow) {
            return contribution(count, xHigh - xLow + 1, yHigh - yLow + 1);
        }
        long sumX = 0;
        long sumY = 0;
        for (int i = start; i < end; i++) {
            sumX += x[ids[i]];
            sumY += y[ids[i]];
        }
        int splitX = (int) (sumX / count);
        int splitY = (int) (sumY / count);
        int[] sizes = new int[4];
        for (int i = start; i < end; i++) {
            sizes[quadrant(x[ids[i]], y[ids[i]], splitX, splitY)]++;
        }
        double expected = count / 4.0;
        double chiSquare = 0;
        for (int size : sizes) {
            double deviation = size - expected;
            chiSquare += deviation * deviation / expected;
        }
        if (!initial && chiSquare < CHI_SQUARE_95_DF3) {
            return contribution(count, xHigh - xLow + 1, yHigh - yLow + 1);
        }
        int[] next = {start, start + sizes[0], start + sizes[0] + sizes[1], end - sizes[3]};
        for (int i = start; i < end; i++) {
            int id = ids[i];
            buffer[next[quadrant(x[id], y[id], splitX, splitY)]++] = id;
        }
        double information = 0;
        for (int q = 0; q < sizes.length; q++) {
            if (sizes[q] == 0) continue;
            boolean upperX = (q & 1) != 0;
            boolean upperY = (q & 2) != 0;
            information += partition(x, y, buffer, ids, next[q] - sizes[q], next[q],
                    upperX ? splitX + 1 : xLow, upperX ? xHigh : splitX,
                    upperY ? splitY + 1 : yLow, upperY ? yHigh : splitY, false);
        }
        return information;
    }

    private static int quadrant(int x, int y, int splitX, int splitY) {
        return (x > splitX ? 1 : 0) + (y > splitY ? 2 : 0);
    }

    private double contribution(int count, int width, int height) {
        double n = samples.length;
        return (count / n) * Math.log((count * n) / ((double) width * height));
    }
}
