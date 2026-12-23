/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.differential;

import java.util.Arrays;

/** Diagonal of the projection used by edgeR filterByExpr for a supplied design. */
public final class ExpressionLeverage {
    private static final double TOLERANCE = 1e-7;

    private ExpressionLeverage() { }

    /**
     * Compute stats::hat(design) with observations in rows. R prepends an intercept
     * even when the supplied columns already span it. Columns with negligible
     * residual norm relative to their original norm are deferred in input order.
     * The caller's design is unchanged.
     *
     * @param design finite, rectangular design with at least one sample
     * @return one leverage per sample
     * @throws IllegalArgumentException if the matrix or numerical result is invalid
     */
    public static double[] hat(double[][] design) {
        if (design == null || design.length == 0 || design[0] == null)
            throw new IllegalArgumentException("Supply a numeric design with at least one sample");
        int n = design.length, p = design[0].length;
        for (int i = 0; i < n; i++) {
            if (design[i] == null || design[i].length != p)
                throw new IllegalArgumentException("Inconsistent design width at sample " + (i + 1));
            for (double value : design[i])
                if (!Double.isFinite(value))
                    throw new IllegalArgumentException("Nonfinite design value at sample " + (i + 1));
        }

        // Process columns lazily. R's dqrdc2 moves rejected columns to the right,
        // leaving the relative order of all later candidate columns unchanged.
        double[][] reflectors = new double[Math.min(n, p + 1)][];
        int rank = 0;
        double[] column = new double[n];
        for (int j = -1; j < p && rank < n; j++) {
            if (j < 0) {
                Arrays.fill(column, 1);
            } else {
                double largest = 0;
                for (double[] row : design) largest = Math.max(largest, Math.abs(row[j]));
                if (largest == 0) continue;
                // Power-of-two scaling protects norms and projections at extreme
                // magnitudes while preserving the relative rank criterion.
                int shift = -Math.getExponent(largest);
                for (int i = 0; i < n; i++) column[i] = Math.scalb(design[i][j], shift);
            }
            double original = norm(column, 0);
            for (int k = 0; k < rank; k++) reflect(reflectors[k], k, column);
            double length = norm(column, rank);
            if (length < TOLERANCE * original) continue;
            if (rank < n - 1) {
                if (column[rank] != 0) length = Math.copySign(length, column[rank]);
                double reciprocal = 1 / length;
                for (int i = rank; i < n; i++) column[i] *= reciprocal;
                column[rank] += 1;
                reflectors[rank] = column;
                column = new double[n];
            }
            rank++;
        }

        // Diag(Q Q') via row sums of the squared thin Q. The last row of a
        // saturated model needs no Householder transformation.
        double[] leverage = new double[n];
        for (int j = 0; j < rank; j++) {
            Arrays.fill(column, 0);
            column[j] = 1;
            for (int k = Math.min(j, n - 2); k >= 0; k--)
                reflect(reflectors[k], k, column);
            for (int i = 0; i < n; i++) leverage[i] += column[i] * column[i];
        }
        for (double value : leverage)
            if (!(value > 0 && value <= 1 + 64 * Math.ulp(1.0) * rank))
                throw new IllegalArgumentException("Invalid design leverage. Check the numeric design");
        return leverage;
    }

    private static double norm(double[] x, int start) {
        double squares = 0;
        for (int i = start; i < x.length; i++) squares += x[i] * x[i];
        return Math.sqrt(squares);
    }

    private static void reflect(double[] direction, int start, double[] x) {
        double dot = 0;
        for (int i = start; i < x.length; i++) dot += direction[i] * x[i];
        double factor = -dot / direction[start];
        for (int i = start; i < x.length; i++) x[i] += factor * direction[i];
    }
}
