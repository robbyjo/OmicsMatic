/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import java.util.List;

import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.CholeskyDecomposition;
import org.apache.commons.math3.linear.NonPositiveDefiniteMatrixException;

/** Cox et al. (2014), equations 1 and 2, summed fractions and natural logarithms. */
final class MaxLfqNormalization {
    private MaxLfqNormalization() {}

    record Fit(double[] factors, double initialObjective, double objective, int iterations, long ratios) {}

    private static final String UNIDENTIFIED =
            "Disconnected samples or underidentified run factors. Supply shared positive peptide "
            + "species across all runs, or choose --normalization none.";

    /** Columns are runs. Zero denotes an absent measurement, never a pseudocount. */
    static Fit fit(List<double[]> species, int[] sampleOfRun) throws IOException {
        int samples = validate(species, sampleOfRun);
        int runs = sampleOfRun.length;
        double[] z = new double[runs];
        Equations current = evaluate(species, sampleOfRun, samples, z);
        if (current.ratios < runs - 1L) throw new IOException(UNIDENTIFIED);
        double initial = current.objective;
        if (runs == samples) {
            // Each log signal is log(X) + z, so a single Laplacian solve is exact.
            double[] solution = current.step(0);
            double objective = evaluate(species, sampleOfRun, samples, solution).objective;
            return result(solution, initial, objective, 1, current.ratios);
        }

        // Levenberg-Marquardt on log factors makes every fitted multiplier positive.
        double damping = 1e-3;
        for (int iteration = 0; iteration <= 200; iteration++) {
            if (current.stationary()) {
                current.step(0); // Damping can conceal a rank-deficient fit.
                return result(z, initial, current.objective, iteration, current.ratios);
            }
            if (iteration == 200 || damping > 1e12) break;
            double[] delta = current.step(damping);
            double largest = 0;
            for (double d : delta) largest = Math.max(largest, Math.abs(d));
            // Keep a single badly scaled trial from extinguishing an entire fraction.
            double scale = largest > 4 ? 4 / largest : 1;
            double[] trial = new double[runs];
            for (int j = 0; j < runs; j++) trial[j] = z[j] + scale * delta[j];
            center(trial);
            Equations candidate = evaluate(species, sampleOfRun, samples, trial);
            if (candidate.objective < current.objective) {
                z = trial;
                current = candidate;
                damping = Math.max(1e-14, damping / 3);
            } else {
                damping *= 10;
            }
        }
        throw new IOException("Delayed normalization did not converge. Check the fraction mapping and "
                + "shared positive peptide signals, or choose --normalization none.");
    }

    private static int validate(List<double[]> species, int[] mapping) throws IOException {
        if (mapping == null || mapping.length < 2 || species == null || species.isEmpty())
            throw new IOException("Provide peptide species and at least two samples for normalization.");
        boolean[] present = new boolean[mapping.length];
        int samples = 0;
        for (int sample : mapping) {
            if (sample < 0 || sample >= mapping.length)
                throw new IOException("Use contiguous zero-based sample indices for all runs.");
            present[sample] = true;
            samples = Math.max(samples, sample + 1);
        }
        if (samples < 2) throw new IOException("Provide at least two distinct samples for normalization.");
        for (int i = 0; i < samples; i++) {
            if (!present[i]) throw new IOException("Use contiguous zero-based sample indices without gaps.");
        }
        for (double[] row : species) {
            if (row == null || row.length != mapping.length)
                throw new IOException("Provide one intensity per run for every peptide species.");
            for (double value : row) {
                if (!Double.isFinite(value) || value < 0)
                    throw new IOException("Use finite, nonnegative intensities with zero for missing values.");
            }
        }
        // The solver needs several dense run-by-run matrices, independent of the number of species.
        if ((long)mapping.length * mapping.length > Runtime.getRuntime().maxMemory() / 80)
            throw new IOException("Insufficient Java heap for run normalization. Increase -Xmx or use "
                    + "--normalization none with previously normalized input.");
        return samples;
    }

    private static void center(double[] logs) {
        double mean = 0;
        for (double v : logs) mean += v;
        mean /= logs.length;
        for (int j = 0; j < logs.length; j++) logs[j] -= mean;
    }

    private static Fit result(double[] z, double initial, double objective, int iterations, long ratios)
            throws IOException {
        double[] factors = new double[z.length];
        for (int j = 0; j < z.length; j++) {
            factors[j] = Math.exp(z[j]);
            if (!(factors[j] > 0) || !Double.isFinite(factors[j]))
                throw new IOException("Run factor outside floating-point range. Check intensity units.");
        }
        if (!Double.isFinite(objective) || objective > initial + 1e-12 * Math.max(1, initial))
            throw new IOException("Unstable normalization objective. Check the run design and intensities.");
        return new Fit(factors, initial, objective, iterations, ratios);
    }

    private static Equations evaluate(List<double[]> species, int[] mapping, int samples, double[] z) {
        int runs = z.length;
        Equations eq = new Equations(runs);
        int[] active = new int[runs], observed = new int[samples];
        double[] y = new double[samples], weight = new double[runs];
        int complete = 0;
        for (double[] x : species) {
            int count = 0, m = 0;
            Arrays.fill(y, Double.NEGATIVE_INFINITY);
            for (int j = 0; j < runs; j++) {
                if (x[j] == 0) continue;
                active[count++] = j;
                int a = mapping[j];
                double v = Math.log(x[j]) + z[j];
                weight[j] = v;
                if (y[a] == Double.NEGATIVE_INFINITY) {
                    observed[m++] = a;
                    y[a] = v;
                } else {
                    y[a] = Math.max(y[a], v) + Math.log1p(Math.exp(-Math.abs(y[a] - v)));
                }
            }
            if (m < 2) continue;
            eq.ratios += (long)m * (m - 1) / 2;
            // Derivative of log(sum_j X_j exp(z_j)) with respect to each contributing z_j.
            for (int p = 0; p < count; p++) {
                int j = active[p];
                weight[j] = count == m ? 1 : Math.exp(weight[j] - y[mapping[j]]);
            }
            // Sum_{A<B} (y_A-y_B)^2 = m sum_A (y_A-mean)^2. Subtract an origin first.
            double origin = y[observed[0]], mean = 0;
            for (int a = 1; a < m; a++) mean += y[observed[a]] - origin;
            mean /= m;
            for (int a = 0; a < m; a++) {
                int i = observed[a];
                y[i] = (y[i] - origin) - mean;
                eq.addLoss(m * y[i] * y[i]);
            }
            boolean dense = runs == samples && m == runs;
            if (dense) complete++;
            for (int p = 0; p < count; p++) {
                int j = active[p];
                eq.gradient[j] += m * y[mapping[j]] * weight[j];
                if (dense) continue;
                // J'J uses m-1 for runs of the same sample, -1 for different samples.
                for (int q = 0; q <= p; q++) {
                    int k = active[q];
                    int c = mapping[j] == mapping[k] ? m - 1 : -1;
                    eq.gram[j][k] += c * weight[j] * weight[k];
                }
            }
        }
        // Complete unfractionated observations share one pair graph.
        if (complete != 0) {
            for (int j = 0; j < runs; j++) {
                eq.gram[j][j] += (double)complete * (runs - 1);
                for (int k = 0; k < j; k++) eq.gram[j][k] -= complete;
            }
        }
        return eq;
    }

    private static final class Equations {
        final double[][] gram;
        final double[] gradient;
        double objective, compensation;
        long ratios;

        Equations(int runs) {
            gram = new double[runs][runs];
            gradient = new double[runs];
        }

        void addLoss(double value) {
            double term = value - compensation;
            double sum = objective + term;
            compensation = (sum - objective) - term;
            objective = sum;
        }

        boolean stationary() {
            // Improvements below roundoff in a nonzero residual norm are no longer measurable.
            double tolerance = 1e-9 + 4e-8 * Math.sqrt(objective);
            for (int j = 0; j < gradient.length; j++)
                if (Math.abs(gradient[j]) > tolerance * Math.sqrt(gram[j][j])) return false;
            return true;
        }

        double[] step(double damping) throws IOException {
            int n = gradient.length;
            double scale = 0;
            for (int j = 0; j < n; j++) scale = Math.max(scale, gram[j][j]);
            if (!(scale > 0)) throw new IOException(UNIDENTIFIED);
            double[][] matrix = new double[n][n];
            double[] rhs = new double[n];
            for (int j = 0; j < n; j++) {
                rhs[j] = -gradient[j] / scale;
                // Only one global scale is arbitrary. A rank-one constraint fixes sum(z) = 0.
                for (int k = 0; k <= j; k++)
                    matrix[k][j] = matrix[j][k] = gram[j][k] / scale + 1.0 / n;
                matrix[j][j] += damping;
            }
            try {
                var factor = new CholeskyDecomposition(new Array2DRowRealMatrix(matrix, false),
                        1e-12, damping == 0 ? 1e-12 : 1e-16);
                double[] solution = factor.getSolver().solve(new ArrayRealVector(rhs, false)).toArray();
                center(solution);
                return solution;
            } catch (NonPositiveDefiniteMatrixException error) {
                throw new IOException(UNIDENTIFIED, error);
            }
        }
    }
}
