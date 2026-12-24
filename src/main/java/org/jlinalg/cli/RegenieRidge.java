/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;

/** Two-level ridge with contiguous held-out folds, using column-major predictors. */
final class RegenieRidge {
    private RegenieRidge() {}
    static final int GRID_SIZE = 5;
    private static final double[] H2 = {0.01, 0.25, 0.50, 0.75, 0.99};
    record Candidate(double h2, double penalty, double mse, boolean selected) {}
    record Result(double[][] loco, Candidate[] candidates) {}

    private static double penalty(int markers, int grid) {
        return markers * (1 - H2[grid]) / H2[grid];
    }

    // Include the remainder in the last fold. Folds use FAM order, even when the
    // final prediction table has to be sorted by joined sample ID.
    static int boundary(int n, int folds, int fold) {
        return fold == folds ? n : fold * (n / folds);
    }

    static double[][] block(double[][] x, double[] y, int markers, int folds) throws IOException {
        var predictions = crossFit(x, y, markers, folds, null);
        for (double[] column : predictions) {
            double mean = 0;
            for (double value : column) mean += value;
            mean /= column.length;
            for (int i = 0; i < column.length; i++) column[i] -= mean;
            double sd = Math.sqrt(RegenieQt.dot(column, column) / (column.length - 1));
            if (!(sd > 0) || !Double.isFinite(sd))
                throw new IOException("Constant or invalid out-of-fold predictor. Check markers and fold membership");
            for (int i = 0; i < column.length; i++) column[i] /= sd;
        }
        return predictions;
    }

    static Result combine(double[][] x, int[] chrom, double[] y, int folds) throws IOException {
        int n = y.length;
        double[][][] weights = new double[folds][GRID_SIZE][];
        double[][] predictions = crossFit(x, y, x.length, folds, weights);
        double[] mse = new double[GRID_SIZE];
        int best = 0;
        for (int g = 0; g < GRID_SIZE; g++) {
            double sum = 0;
            for (int i = 0; i < n; i++) {
                double error = predictions[g][i] - y[i];
                sum += error * error;
            }
            mse[g] = sum / n;
            if (!Double.isFinite(mse[g])) throw new IOException("Nonfinite ridge prediction error");
            if (mse[g] < mse[best]) best = g;
        }
        Candidate[] candidates = new Candidate[GRID_SIZE];
        for (int g = 0; g < GRID_SIZE; g++)
            candidates[g] = new Candidate(H2[g], penalty(x.length, g), mse[g], g == best);

        // Keep each person's held-out coefficients. A whole-cohort refit leaks
        // phenotypes into the predictors used by step 2.
        double[][] loco = new double[23][n];
        for (int f = 0; f < folds; f++) {
            int begin = boundary(n, folds, f), end = boundary(n, folds, f + 1);
            for (int j = 0; j < x.length; j++) {
                double[] contribution = loco[chrom[j] - 1];
                double coefficient = weights[f][best][j];
                for (int i = begin; i < end; i++) contribution[i] += x[j][i] * coefficient;
            }
        }
        for (int i = 0; i < n; i++) {
            double full = 0;
            for (double[] row : loco) full += row[i];
            for (double[] row : loco) row[i] = full - row[i];
        }
        return new Result(loco, candidates);
    }

    private static double[][] crossFit(double[][] x, double[] y, int markers, int folds,
                                        double[][][] coefficients) throws IOException {
        int n = y.length, p = x.length;
        double[][] predictions = new double[GRID_SIZE][n];
        boolean dual = p > n - n / folds;
        // The smaller system is in sample space when predictors outnumber training samples.
        double[][] total = dual ? null : gram(x, y, 0, n);
        for (int f = 0; f < folds; f++) {
            int begin = boundary(n, folds, f), end = boundary(n, folds, f + 1);
            int train = n - (end - begin);
            double[][] system;
            if (dual) {
                system = new double[train][];
                for (int i = 0; i < train; i++) {
                    int row = i < begin ? i : i + end - begin;
                    double[] target = system[i] = new double[i + 2];
                    for (double[] col : x) {
                        double value = col[row];
                        for (int j = 0; j <= i; j++)
                            target[j] += value * col[j < begin ? j : j + end - begin];
                    }
                    target[i + 1] = y[row];
                }
            } else {
                system = gram(x, y, begin, end);
                for (int j = 0; j < p; j++)
                    for (int k = 0; k <= j + 1; k++) system[j][k] = total[j][k] - system[j][k];
            }
            for (int g = 0; g < GRID_SIZE; g++) {
                double[] solution = solve(system, penalty(markers, g));
                double[] beta = solution;
                if (dual) {
                    beta = new double[p];
                    for (int j = 0; j < p; j++) {
                        double sum = 0;
                        for (int k = 0; k < train; k++)
                            sum += x[j][k < begin ? k : k + end - begin] * solution[k];
                        beta[j] = sum;
                    }
                }
                if (coefficients != null) coefficients[f][g] = beta;
                for (int j = 0; j < p; j++) {
                    double b = beta[j];
                    for (int i = begin; i < end; i++) predictions[g][i] += x[j][i] * b;
                }
            }
        }
        return predictions;
    }

    // Lower triangle of X'X with the right hand side X'y after each diagonal.
    private static double[][] gram(double[][] x, double[] y, int begin, int end) {
        double[][] rows = new double[x.length][];
        for (int j = 0; j < x.length; j++) {
            double[] row = rows[j] = new double[j + 2];
            for (int k = 0; k <= j + 1; k++) {
                double[] b = k == j + 1 ? y : x[k];
                double sum = 0;
                for (int i = begin; i < end; i++) sum += x[j][i] * b[i];
                row[k] = sum;
            }
        }
        return rows;
    }

    /** Cholesky factorization of the positively penalized system, then two triangular solves. */
    private static double[] solve(double[][] system, double lambda) throws IOException {
        int n = system.length;
        double[][] lower = new double[n][];
        double[] beta = new double[n];
        for (int i = 0; i < n; i++) {
            double[] row = lower[i] = Arrays.copyOf(system[i], i + 1);
            row[i] += lambda;
            double b = system[i][i + 1];
            for (int j = 0; j <= i; j++) {
                double value = row[j];
                for (int k = 0; k < j; k++) value -= row[k] * lower[j][k];
                if (i == j) {
                    if (!(value > 0) || !Double.isFinite(value))
                        throw new IOException("Unstable penalized system. Review the fit design and marker panel");
                    row[i] = Math.sqrt(value);
                } else {
                    row[j] = value / lower[j][j];
                    b -= row[j] * beta[j];
                }
            }
            beta[i] = b / row[i];
        }
        for (int i = n - 1; i >= 0; i--) {
            beta[i] /= lower[i][i];
            for (int j = 0; j < i; j++) beta[j] -= lower[i][j] * beta[i];
        }
        return beta;
    }
}
