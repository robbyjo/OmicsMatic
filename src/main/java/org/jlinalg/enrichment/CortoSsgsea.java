/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.enrichment;

import java.util.Arrays;
import java.util.Comparator;
import jdistlib.Normal;
import org.jlinalg.settest.RSourceColumnSum;

/** Unweighted ssGSEA/arena scoring as defined by the corto 1.2.2 and 1.2.4 releases. */
public final class CortoSsgsea {
    private CortoSsgsea() {}

    /** Center and scale each gene across samples in place. A missing rank is later assigned score zero. */
    public static void scaleCohort(double[][] samples) {
        for (int g = 0; g < samples[0].length; g++) {
            RSourceColumnSum sum = new RSourceColumnSum();
            int measured = 0;
            for (double[] sample : samples) {
                if (!Double.isNaN(sample[g])) {
                    sum.add(sample[g]);
                    measured++;
                }
            }
            double mean = measured == 0 ? Double.NaN : sum.mean(measured);
            if (!Double.isFinite(mean)) {
                for (double[] sample : samples) sample[g] = Double.NaN;
                continue;
            }
            RSourceColumnSum squares = new RSourceColumnSum();
            int centered = 0;
            for (double[] sample : samples) {
                sample[g] -= mean;
                if (!Double.isNaN(sample[g])) {
                    squares.add(sample[g] * sample[g]);
                    centered++;
                }
            }
            double sumSquares = squares.value();
            if (sumSquares == Double.MAX_VALUE) {
                // R's scalar sum() clamps an extended sum above DBL_MAX before conversion.
                squares.add(-Double.MAX_VALUE);
                if (squares.value() > 0) sumSquares = Double.POSITIVE_INFINITY;
            }
            double sd = Math.sqrt(sumSquares / Math.max(1, centered - 1));
            for (double[] sample : samples) sample[g] /= sd;
        }
    }

    /** Average ascending ranks, excluding NA/NaN while retaining both infinities. */
    public static double[] normalScores(double[] sample) {
        Integer[] order = new Integer[sample.length];
        int n = 0;
        for (int i = 0; i < sample.length; i++) if (!Double.isNaN(sample[i])) order[n++] = i;
        Arrays.sort(order, 0, n, Comparator.comparingDouble(i -> sample[i]));
        double[] scores = new double[sample.length];
        for (int i = 0; i < n;) {
            int j = i + 1;
            while (j < n && sample[order[j]] == sample[order[i]]) j++;
            double p = ((i + 1.0 + j) / 2.0) / (n + 1.0);
            double q = Normal.quantile(p, 0, 1, true, false);
            for (int k = i; k < j; k++) scores[order[k]] = q;
            i = j;
        }
        return scores;
    }

    /** Multiplication by the group's relative indicator weights, followed by corto's sqrt(size) factor. */
    public static double score(double[] scores, int[] matchedRows) {
        if (matchedRows.length == 0) return Double.NaN;
        double weight = 1.0 / matchedRows.length;
        double value = 0;
        for (int row : matchedRows) value += weight * scores[row];
        return value * Math.sqrt(matchedRows.length);
    }
}
