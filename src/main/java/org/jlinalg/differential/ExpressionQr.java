/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.differential;

import java.util.Arrays;

/* Ordered, rank-revealing Householder QR shared by edgeR leverage and limma.
 * Each accepted column stores R above the diagonal and a reflector below it.
 * Keep the original position of every estimable coefficient. */
final class ExpressionQr {
    private static final double TOLERANCE = 1e-7;
    private final double[][] reflectors;
    private final double[] diagonal;
    private final int[] indices, shifts;
    private final int n, width;
    private int rank;

    ExpressionQr(double[][] design, boolean intercept) {
        if (design == null || design.length == 0 || design[0] == null)
            throw new IllegalArgumentException("Supply a numeric design with at least one sample");
        n = design.length;
        int p = design[0].length, offset = intercept ? 1 : 0;
        width = p + offset;
        for (int i = 0; i < n; i++) {
            if (design[i] == null || design[i].length != p)
                throw new IllegalArgumentException("Inconsistent design width at sample " + (i + 1));
            for (double value : design[i])
                if (!Double.isFinite(value))
                    throw new IllegalArgumentException("Nonfinite design value at sample " + (i + 1));
        }

        // Process columns lazily. R's dqrdc2 moves rejected columns to the right,
        // leaving the relative order of all later candidate columns unchanged.
        int size = Math.min(n, width);
        reflectors = new double[size][];
        diagonal = new double[size];
        indices = new int[size];
        shifts = new int[size];
        double[] column = new double[n];
        for (int j = -offset; j < p && rank < n; j++) {
            int shift = 0;
            if (j < 0) {
                Arrays.fill(column, 1);
            } else {
                double largest = 0;
                for (double[] row : design) largest = Math.max(largest, Math.abs(row[j]));
                if (largest == 0) continue;
                // Power-of-two scaling protects norms and projections at extreme
                // magnitudes while preserving the relative rank criterion.
                shift = -Math.getExponent(largest);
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
                diagonal[rank] = -length;
            } else {
                diagonal[rank] = column[rank];
            }
            indices[rank] = j + offset;
            shifts[rank] = shift;
            reflectors[rank++] = column;
            column = new double[n];
        }

    }

    int rank() { return rank; }

    // Overwrite y with residuals only when required by robust regression.
    double[] solve(double[] y, boolean residuals) {
        int count = Math.min(n - 1, rank);
        for (int k = 0; k < count; k++) reflect(reflectors[k], k, y);
        double[] beta = backsolve(y);
        if (residuals) {
            Arrays.fill(y, 0, rank, 0);
            for (int k = count - 1; k >= 0; k--) reflect(reflectors[k], k, y);
        }
        return beta;
    }

    // Cross-products of these rows give the coefficient covariance up to sigma^2.
    double[][] inverseR() {
        if (rank != width) throw new IllegalArgumentException("A full-rank design is required");
        double[][] inverse = new double[width][width];
        for (int j = 0; j < width; j++) {
            double[] rhs = new double[width];
            rhs[j] = 1;
            double[] column = backsolve(rhs);
            for (int i = 0; i <= j; i++) inverse[i][j] = column[i];
        }
        return inverse;
    }

    private double[] backsolve(double[] y) {
        double[] beta = new double[width];
        Arrays.fill(beta, Double.NaN);
        for (int j = rank - 1; j >= 0; j--) {
            double scaled = y[j] / diagonal[j];
            beta[indices[j]] = Math.scalb(scaled, shifts[j]);
            if (!Double.isFinite(beta[indices[j]]))
                throw new IllegalArgumentException("Regression overflow. Check input scales");
            for (int i = 0; i < j; i++) y[i] -= scaled * reflectors[j][i];
        }
        return beta;
    }

    double[] leverage() {
        double[] column = new double[n];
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
