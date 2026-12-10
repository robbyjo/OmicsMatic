/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import jdistlib.Normal;
import jdistlib.accelerator.CpuComputeBackend;
import org.apache.commons.math3.analysis.solvers.BrentSolver;
import org.apache.commons.math3.exception.MathIllegalArgumentException;
import org.apache.commons.math3.exception.MathIllegalStateException;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.EigenDecomposition;
import org.apache.commons.math3.linear.RealMatrix;

/** Signed chi-square mixture from the reduced (no marginal epistasis) moment fit. */
final class MvMapitMixture {
    private MvMapitMixture() {}
    record Tail(double p, String method, String status) {}

    static Tail test(double estimate, double[][][] a, double[][] s, double[] hCoefficients, double[] q,
                     double accuracy) {
        double[][] sub = {{s[1][1], s[1][2]}, {s[2][1], s[2][2]}};
        double[][] inverse = MvMapitMoments.inverseGram(sub);
        if (inverse == null) return unavailable("davies", "SINGULAR_NULL_MOMENTS");
        double[] delta = MvMapitMoments.multiply(inverse, new double[]{q[1], q[2]});
        int n = a[0].length;
        double[][] nullCov = new double[n][n];
        double[][] h = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j <= i; j++) {
                nullCov[i][j] = nullCov[j][i] = delta[0] * a[1][i][j] + delta[1] * a[2][i][j];
                double value = 0;
                for (int k = 0; k < 3; k++) value += hCoefficients[k] * a[k][i][j];
                h[i][j] = h[j][i] = value;
            }
        }
        double[] lambda;
        boolean jacobiUsed;
        try {
            var nullModel = spectrum(nullCov, true);
            var vectors = nullModel.vectors();
            double[] eigenvalues = nullModel.values();
            var rotated = vectors.transpose().multiply(new Array2DRowRealMatrix(h, false)).multiply(vectors);
            // Nonzero eigenvalues of sqrt(V0+) H sqrt(V0+) in the null covariance eigenbasis.
            double[][] symmetric = new double[n][n];
            for (int i = 0; i < n; i++) {
                double left = Math.sqrt(Math.max(0, eigenvalues[i]));
                for (int j = 0; j <= i; j++) {
                    double right = Math.sqrt(Math.max(0, eigenvalues[j]));
                    symmetric[i][j] = symmetric[j][i] = left * right *
                            (rotated.getEntry(i, j) + rotated.getEntry(j, i)) / 2;
                }
            }
            var mixture = spectrum(symmetric, false);
            lambda = mixture.values();
            jacobiUsed = nullModel.jacobiUsed() || mixture.jacobiUsed();
        } catch (IllegalStateException | IllegalArgumentException ex) {
            return unavailable("davies", "EIGENDECOMPOSITION_FAILED");
        }
        if (Arrays.stream(lambda).allMatch(v -> v == 0)) return unavailable("davies", "ZERO_NULL_SPECTRUM");
        // Both eigensolvers supply decreasing mixture weights, as in the R wrapper.
        try {
            double upper = SeakNativeDavies.survival(estimate, lambda, 1_000_000, accuracy);
            double p = twoSided(upper);
            if (Double.isFinite(p)) return new Tail(p, "davies", jacobiUsed ? "DAVIES_EIGENSOLVER_RETRY" : "OK");
        } catch (ArithmeticException ex) { /* AS 155 nonconvergence triggers the published fallback. */ }
        double p = twoSided(saddlepointUpper(estimate, lambda));
        return Double.isFinite(p) ? new Tail(p, "saddlepoint", "DAVIES_FALLBACK")
                                 : unavailable("saddlepoint", "MIXTURE_TAIL_UNREPORTABLE");
    }

    record Spectrum(double[] values, RealMatrix vectors, boolean jacobiUsed) {}

    private static Spectrum spectrum(double[][] matrix, boolean needVectors) {
        try {
            var decomposition = new EigenDecomposition(new Array2DRowRealMatrix(matrix, false));
            return new Spectrum(decomposition.getRealEigenvalues(), needVectors ? decomposition.getV() : null, false);
        } catch (MathIllegalArgumentException | MathIllegalStateException ex) {
            // Tridiagonal QL can exhaust its iteration limit on a clustered spectrum.
            return jacobiSpectrum(matrix, needVectors);
        }
    }

    static Spectrum jacobiSpectrum(double[][] matrix, boolean needVectors) {
        int n = matrix.length;
        double[] flat = new double[Math.multiplyExact(n, n)];
        for (int i = 0; i < n; i++) System.arraycopy(matrix[i], 0, flat, i * n, n);
        var eigen = new CpuComputeBackend().dsyev(flat, n);
        double[] ascending = eigen.eigenvalues();
        double[] columns = eigen.eigenvectors();
        double[] values = new double[n];
        double[][] vectors = needVectors ? new double[n][n] : null;
        // JDistlib uses increasing eigenvalues with eigenvectors as columns in row-major storage.
        for (int j = 0; j < n; j++) {
            values[j] = ascending[n - 1 - j];
            if (!Double.isFinite(values[j])) throw new IllegalStateException("Nonfinite Jacobi eigenvalue");
            if (needVectors) {
                for (int i = 0; i < n; i++) vectors[i][j] = columns[i * n + n - 1 - j];
            }
        }
        return new Spectrum(values, needVectors ? new Array2DRowRealMatrix(vectors, false) : null, true);
    }

    private static Tail unavailable(String method, String reason) {
        return new Tail(Double.NaN, method, reason);
    }

    private static double twoSided(double upper) {
        return upper >= 0 && upper <= 1 ? 2 * Math.min(upper, 1 - upper) : Double.NaN;
    }

    static double saddlepointUpper(double estimate, double[] lambda) {
        double maximum = Arrays.stream(lambda).max().orElse(0);
        if (!(maximum > 0)) return Double.NaN;
        double[] scaled = Arrays.stream(lambda).map(v -> v / maximum).toArray();
        double x = estimate / maximum;
        double minimum = Arrays.stream(scaled).min().orElse(0);
        double lower;
        if (minimum < 0) lower = 0.99999 / (2 * minimum);
        else if (x > Arrays.stream(scaled).sum()) lower = -0.01;
        else lower = -scaled.length / (2 * x);
        if (!Double.isFinite(lower)) return Double.NaN;
        try {
            double zeta = new BrentSolver(1e-8).solve(200, z -> {
                double sum = -x;
                for (double v : scaled) sum += v / (1 - 2 * z * v);
                return sum;
            }, lower, 0.99999 / 2);
            if (Math.abs(zeta) < 1e-4) return Double.NaN;
            double cumulant = 0;
            double curvature = 0;
            for (double v : scaled) {
                cumulant -= 0.5 * Math.log1p(-2 * zeta * v);
                double term = v / (1 - 2 * zeta * v);
                curvature += 2 * term * term;
            }
            double w = Math.copySign(Math.sqrt(2 * (zeta * x - cumulant)), zeta);
            double v = zeta * Math.sqrt(curvature);
            return Normal.cumulative(w + Math.log(v / w) / w, 0, 1, false, false);
        } catch (MathIllegalArgumentException | MathIllegalStateException ex) {
            return Double.NaN;
        }
    }
}
