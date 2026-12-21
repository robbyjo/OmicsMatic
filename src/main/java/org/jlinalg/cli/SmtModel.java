/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import java.util.stream.IntStream;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.DecompositionSolver;
import org.apache.commons.math3.linear.LUDecomposition;

/** SMTpred single-trait combination, following uqrmaie1/smtpred at 563ba907aaf2. */
final class SmtModel {
    // The original main() passes this constant even if --mtot was supplied.
    private static final double OLS_MARKERS = 1_000_000;

    private SmtModel() {}

    /** Weight rows are target traits, columns are source traits. */
    record Result(double[][] weights, double[] variances) {
        /** Both matrices are trait by observation, after intersecting and aligning IDs. */
        double[][] apply(double[][] traits) throws IOException {
            int count = weights.length;
            if (traits == null || traits.length != count)
                throw new IOException("Expected one aligned score or effect vector per trait");
            if (traits[0] == null || traits[0].length < 2)
                throw new IOException("Need at least two common rows to standardize SMTpred inputs");
            int size = traits[0].length;
            double[][] result = new double[count][size];
            for (int j = 0; j < count; j++) {
                double[] row = traits[j];
                if (row == null || row.length != size)
                    throw new IOException("Align the rows for trait " + (j + 1) + " before weighting");
                double mean = Arrays.stream(row).average().orElseThrow();
                if (!Double.isFinite(mean))
                    throw new IOException("Nonfinite input or mean for trait " + (j + 1));
                // scipy.stats.zscore uses the population standard deviation (ddof=0).
                double ss = 0;
                boolean constant = true;
                for (double value : row) {
                    if (value != row[0]) constant = false;
                    double delta = value - mean;
                    ss += delta * delta;
                }
                double sd = Math.sqrt(ss / size);
                if (constant || !(sd > 0 && Double.isFinite(sd)))
                    throw new IOException("Constant or invalid scores or effects for trait " + (j + 1)
                            + ". Check the shared rows and their variance");
                double expectedSd = Math.sqrt(variances[j]);
                for (int k = 0; k < size; k++) {
                    double adjusted = (row[k] - mean) / sd * expectedSd;
                    for (int i = 0; i < count; i++) result[i][k] += adjusted * weights[i][j];
                }
            }
            for (double[] row : result)
                for (double value : row)
                    if (!Double.isFinite(value)) throw new IOException("Nonfinite combined score or effect");
            return result;
        }
    }

    /** rg contains the strict upper triangle in row order, e.g. (1,2), (1,3), (2,3). */
    static Result fit(double[] n, double[] h2, double[] rg, boolean blup, double meff) throws IOException {
        if (n == null || h2 == null || n.length < 2 || n.length != h2.length)
            throw new IOException("Supply matching N and h2 estimates for at least two traits");
        int count = n.length;
        if (rg == null || rg.length != (long)count * (count - 1) / 2)
            throw new IOException("Supply one genetic correlation per pair of traits");
        if (blup && !(meff > 0 && Double.isFinite(meff)))
            throw new IOException("BLUP requires a positive finite effective marker count (meff)");
        double markers = blup ? meff : OLS_MARKERS;
        double[] variances = new double[count];
        double[] scale = new double[count];
        double[][] v = new double[count][count];
        double[][] c = new double[count][count];
        for (int i = 0; i < count; i++) {
            if (!(n[i] > 0 && Double.isFinite(n[i])))
                throw new IOException("Require a positive finite N for trait " + (i + 1));
            double h = h2[i];
            if (!Double.isFinite(h) || h < 0 || (blup && h == 0))
                throw new IOException("Require a finite " + (blup ? "positive" : "nonnegative")
                        + " h2 for trait " + (i + 1));
            if (blup) {
                double k = meff / n[i];
                // Rationalize the smaller quadratic root to avoid subtracting nearly equal terms.
                double discriminant = (k - h) * (k - h) + 4 * k * h * (1 - h);
                double r2 = 2 * h * h / (k + h + Math.sqrt(discriminant));
                scale[i] = r2 / h;
                variances[i] = r2 / meff;
                c[i][i] = variances[i];
            } else {
                scale[i] = 1;
                c[i][i] = h / markers;
                variances[i] = c[i][i] + 1 / n[i];
            }
            if (!(variances[i] > 0 && Double.isFinite(variances[i]) && Double.isFinite(scale[i])))
                throw new IOException("Undefined expected variance for trait " + (i + 1)
                        + ". Check h2, N and marker count");
            v[i][i] = variances[i];
        }
        int pair = 0;
        for (int i = 0; i < count; i++) {
            for (int j = i + 1; j < count; j++) {
                double genetic = rg[pair++] * Math.sqrt(h2[i]) * Math.sqrt(h2[j]);
                // C scales the predictor only. V scales both predictors.
                c[i][j] = genetic * scale[j] / markers;
                c[j][i] = genetic * scale[i] / markers;
                v[i][j] = v[j][i] = genetic * scale[i] * scale[j] / markers;
                if (!Double.isFinite(v[i][j]) || !Double.isFinite(c[i][j]) || !Double.isFinite(c[j][i]))
                    throw new IOException("Invalid genetic correlation or covariance for traits "
                            + (i + 1) + " and " + (j + 1));
            }
        }
        return new Result(solve(v, c, variances), variances);
    }

    private static double[][] solve(double[][] v, double[][] c, double[] variances) throws IOException {
        int count = v.length;
        double[][] weights = new double[count][count];
        double[] sd = Arrays.stream(variances).map(Math::sqrt).toArray();
        DecompositionSolver full = null;
        for (int target = 0; target < count; target++) {
            // The source excludes zero-covariance predictors even if indirectly correlated.
            double[] row = v[target];
            int[] active = IntStream.range(0, count).filter(j -> row[j] != 0).toArray();
            int size = active.length;
            DecompositionSolver solver = size == count ? full : null;
            if (solver == null) {
                // Solve on the correlation scale so the pivot threshold is independent of N and meff.
                double[][] matrix = new double[size][size];
                for (int i = 0; i < size; i++) {
                    int a = active[i];
                    matrix[i][i] = 1;
                    for (int j = i + 1; j < size; j++) {
                        int b = active[j];
                        double entry = v[a][b] / sd[a] / sd[b];
                        if (!Double.isFinite(entry)) throw new IOException("Nonfinite scaled covariance");
                        matrix[i][j] = matrix[j][i] = entry;
                    }
                }
                solver = new LUDecomposition(new Array2DRowRealMatrix(matrix, false),
                        size * Math.ulp(1.0)).getSolver();
                if (!solver.isNonSingular())
                    throw new IOException("Singular predictor covariance for trait " + (target + 1)
                            + ". Check the genetic correlations and redundant predictors");
                if (size == count) full = solver;
            }
            double[] rhs = new double[size];
            for (int j = 0; j < size; j++) rhs[j] = c[target][active[j]] / sd[active[j]];
            var solution = solver.solve(new ArrayRealVector(rhs, false));
            for (int j = 0; j < size; j++) {
                int source = active[j];
                double w = solution.getEntry(j) / sd[source];
                if (!Double.isFinite(w)) throw new IOException("Nonfinite weight for trait " + (target + 1));
                weights[target][source] = w;
            }
        }
        return weights;
    }
}
