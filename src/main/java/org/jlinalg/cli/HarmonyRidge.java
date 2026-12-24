/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;

/** Harmony mixture-of-experts correction for fixed responsibilities.
 *  Reference: harmonypy v0.0.10, harmonypy/harmony.py, moe_correct_ridge.
 *  https://github.com/slowkow/harmonypy/blob/v0.0.10/harmonypy/harmony.py
 */
final class HarmonyRidge {
    private HarmonyRidge() {}

    /**
     * All rows are cells in the same order. Each categorical variable uses its own
     * disjoint set of indices into penalties. The caller bounds the level count
     * for a dense Cholesky factor. Return unnormalized corrected coordinates.
     */
    static double[][] correct(double[][] x, double[][] memberships, int[][] categories, double[] penalties) {
        validate(x, memberships, categories, penalties);
        int n = x.length, d = x[0].length, size = 1 + penalties.length;
        double[][] result = new double[n][];
        for (int i = 0; i < n; i++) result[i] = x[i].clone();

        // Store only the lower triangle. Each design row has one intercept
        // and one active indicator per covariate, regardless of level count.
        double[][] gram = new double[size][], rhs = new double[size][d];
        for (int a = 0; a < size; a++) gram[a] = new double[a + 1];
        int[] active = new int[1 + categories[0].length];
        for (int k = 0; k < memberships[0].length; k++) {
            for (int a = 0; a < size; a++) {
                Arrays.fill(gram[a], 0);
                Arrays.fill(rhs[a], 0);
            }
            for (int i = 0; i < n; i++) {
                double w = memberships[i][k];
                if (w == 0) continue;
                for (int v = 0; v < categories[i].length; v++) active[v + 1] = 1 + categories[i][v];
                for (int a : active) {
                    for (int b : active) if (a >= b) gram[a][b] += w;
                    for (int j = 0; j < d; j++) rhs[a][j] += w * x[i][j];
                }
            }
            if (gram[0][0] == 0)
                throw new IllegalArgumentException("Empty Harmony cluster " + (k + 1) + ". Check memberships or reduce the cluster count");
            for (int a = 1; a < size; a++) gram[a][a] += penalties[a - 1];
            solve(gram, rhs);

            // Each fit used the original coordinates. Leave the intercept in place.
            for (int i = 0; i < n; i++) {
                double w = memberships[i][k];
                if (w == 0) continue;
                for (int j = 0; j < d; j++) {
                    double effect = 0;
                    for (int id : categories[i]) effect += rhs[id + 1][j];
                    result[i][j] -= w * effect;
                    if (!Double.isFinite(result[i][j]))
                        throw new IllegalArgumentException("Nonfinite Harmony correction. Check PC scale and ridge penalties");
                }
            }
        }
        return result;
    }

    /** Factor the weighted, penalized Gram matrix in place and solve all PC columns. */
    private static void solve(double[][] l, double[][] rhs) {
        int n = l.length, d = rhs[0].length;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j <= i; j++) {
                double value = l[i][j];
                for (int h = 0; h < j; h++) value -= l[i][h] * l[j][h];
                if (i == j) {
                    if (!(value > 0 && Double.isFinite(value)))
                        throw new IllegalArgumentException("Singular Harmony ridge system. Check cluster masses and ridge penalties");
                    l[i][i] = Math.sqrt(value);
                } else {
                    l[i][j] = value / l[j][j];
                    for (int c = 0; c < d; c++) rhs[i][c] -= l[i][j] * rhs[j][c];
                }
            }
            for (int c = 0; c < d; c++) rhs[i][c] /= l[i][i];
        }
        for (int i = n - 1; i >= 0; i--) {
            for (int j = i + 1; j < n; j++)
                for (int c = 0; c < d; c++) rhs[i][c] -= l[j][i] * rhs[j][c];
            for (int c = 0; c < d; c++) rhs[i][c] /= l[i][i];
        }
    }

    private static void validate(double[][] x, double[][] r, int[][] ids, double[] penalties) {
        if (x == null || r == null || ids == null || penalties == null || penalties.length == 0
                || x.length == 0 || r.length != x.length || ids.length != x.length
                || x[0] == null || r[0] == null || ids[0] == null
                || x[0].length == 0 || r[0].length == 0 || ids[0].length == 0)
            throw new IllegalArgumentException("Supply nonempty, aligned Harmony coordinates, memberships, categories and penalties");
        for (double penalty : penalties)
            if (!(penalty > 0 && Double.isFinite(penalty)))
                throw new IllegalArgumentException("Use positive finite Harmony ridge penalties");
        int[] owner = new int[penalties.length];
        for (int i = 0; i < x.length; i++) {
            if (x[i] == null || x[i].length != x[0].length || r[i] == null || r[i].length != r[0].length
                    || ids[i] == null || ids[i].length != ids[0].length)
                throw new IllegalArgumentException("Inconsistent Harmony dimensions at row " + (i + 1));
            for (double pc : x[i]) if (!Double.isFinite(pc))
                throw new IllegalArgumentException("Nonfinite Harmony coordinate at row " + (i + 1));
            double sum = 0;
            for (double w : r[i]) {
                if (!(w >= 0 && w <= 1)) throw new IllegalArgumentException("Invalid Harmony membership at row " + (i + 1));
                sum += w;
            }
            if (Math.abs(sum - 1) > 1e-9)
                throw new IllegalArgumentException("Harmony memberships must sum to one at row " + (i + 1));
            for (int v = 0; v < ids[i].length; v++) {
                int id = ids[i][v];
                if (id < 0 || id >= owner.length || (owner[id] != 0 && owner[id] != v + 1))
                    throw new IllegalArgumentException("Assign distinct in-range Harmony level IDs across variables at row " + (i + 1));
                owner[id] = v + 1;
            }
        }
    }
}
