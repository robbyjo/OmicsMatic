/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import jdistlib.Normal;

/** R050 fixed-effect ML trends in quantile slopes, conditional on their joint sampling covariance. */
final class ScoreTrend {
    private ScoreTrend() {}

    record Fit(double[] beta, double[] se, double[] p, double logLikelihood, double q,
               double qm, double qmP) {}
    record Result(Fit linear, Fit quadratic, double likelihoodRatio, double p) {}

    /** Coefficients are in intercept, tau, tau-squared order. Rows of all inputs must correspond. */
    static Result fit(double[] tau, double[] slopes, double[][] covariance) throws IOException {
        if (tau == null || slopes == null || covariance == null || tau.length < 3
                || tau.length != slopes.length || tau.length != covariance.length)
            throw new IOException("Supply at least three quantiles with matching slopes and covariance");
        int n = tau.length;
        double[][] rows = new double[n][4];
        for (int i = 0; i < n; i++) {
            if (!(tau[i] > 0 && tau[i] < 1) || !Double.isFinite(slopes[i]))
                throw new IOException("Check quantile and slope at row " + (i + 1));
            rows[i][0] = 1;
            rows[i][1] = tau[i];
            rows[i][2] = tau[i] * tau[i];
            rows[i][3] = slopes[i] - slopes[0];
        }
        double constant = n * Math.log(2 * Math.PI) + whiten(rows, covariance);
        triangularize(rows);

        // The third orthogonal direction is the entire improvement from adding tau squared.
        // Projecting it directly avoids subtracting two potentially very large residual sums.
        double lr = rows[2][3] * rows[2][3];
        double q = 0;
        for (int i = 3; i < n; i++) q = Math.fma(rows[i][3], rows[i][3], q);
        Fit linear = summarize(rows, 2, slopes[0], q + lr, constant);
        Fit quadratic = summarize(rows, 3, slopes[0], q, constant);
        return new Result(linear, quadratic, lr, twoSided(rows[2][3]));
    }

    // V = D L L' D with D the marginal standard deviations. Cholesky pivots of the
    // correlation matrix are dimensionless even for very small bootstrap variances.
    private static double whiten(double[][] rows, double[][] v) throws IOException {
        int n = rows.length;
        double[] sd = new double[n];
        for (int i = 0; i < n; i++) {
            if (v[i] == null || v[i].length != n || !Double.isFinite(v[i][i]) || !(v[i][i] > 0))
                throw new IOException("Expected a square covariance with finite positive diagonal at row " + (i + 1));
            sd[i] = Math.sqrt(v[i][i]);
        }
        double[][] l = new double[n][];
        double logDet = 0;
        for (int i = 0; i < n; i++) {
            l[i] = new double[i + 1];
            for (int j = 0; j <= i; j++) {
                double x = 1;
                if (i != j) {
                    double a = v[i][j] / sd[i] / sd[j], b = v[j][i] / sd[i] / sd[j];
                    if (!Double.isFinite(a) || !Double.isFinite(b) || Math.abs(a - b) > 1e-12)
                        throw new IOException("Expected finite symmetric sampling covariance");
                    x = (a + b) / 2;
                }
                for (int k = 0; k < j; k++) x = Math.fma(-l[i][k], l[j][k], x);
                if (i == j) {
                    if (!(x > n * Math.ulp(1.0)))
                        throw new IOException("Sampling covariance is singular or not positive definite. "
                                + "Check the quantiles and increase the number of bootstrap draws");
                    l[i][i] = Math.sqrt(x);
                } else {
                    l[i][j] = x / l[j][j];
                }
            }
            logDet += 2 * (Math.log(sd[i]) + Math.log(l[i][i]));
            // Forward substitution for the entire augmented design, without forming V inverse.
            for (int col = 0; col < 4; col++) {
                double value = rows[i][col] / sd[i];
                for (int j = 0; j < i; j++) value = Math.fma(-l[i][j], rows[j][col], value);
                rows[i][col] = value / l[i][i];
                if (!Double.isFinite(rows[i][col])) throw new IOException("Check covariance and slope scales");
            }
        }
        return logDet;
    }

    /** Givens QR preserves the nested linear and quadratic subspaces in a single pass. */
    private static void triangularize(double[][] rows) throws IOException {
        for (int j = 0; j < 3; j++) {
            double norm = 0;
            for (double[] row : rows) norm = Math.hypot(norm, row[j]);
            for (int i = j + 1; i < rows.length; i++) {
                if (rows[i][j] == 0) continue;
                double r = Math.hypot(rows[j][j], rows[i][j]);
                double c = rows[j][j] / r, s = rows[i][j] / r;
                rows[j][j] = r;
                rows[i][j] = 0;
                for (int k = j + 1; k < 4; k++) {
                    double a = rows[j][k], b = rows[i][k];
                    rows[j][k] = Math.fma(c, a, s * b);
                    rows[i][k] = Math.fma(c, b, -s * a);
                }
            }
            if (!(Math.abs(rows[j][j]) > norm * rows.length * Math.ulp(1.0)))
                throw new IOException("Rank-deficient trend design. Supply at least three distinct quantiles");
        }
    }

    private static Fit summarize(double[][] r, int size, double origin, double q, double constant)
            throws IOException {
        double[] beta = new double[size], se = new double[size], p = new double[size];
        for (int i = size - 1; i >= 0; i--) {
            double value = r[i][3];
            for (int j = i + 1; j < size; j++) value = Math.fma(-r[i][j], beta[j], value);
            beta[i] = value / r[i][i] + (i == 0 ? origin : 0);

            // With known V the standard error equals ||u|| for R' u = e_i.
            double[] u = new double[size];
            for (int j = i; j < size; j++) {
                double rhs = i == j ? 1 : 0;
                for (int k = i; k < j; k++) rhs = Math.fma(-r[k][j], u[k], rhs);
                u[j] = rhs / r[j][j];
                se[i] = Math.hypot(se[i], u[j]);
            }
            if (!Double.isFinite(beta[i]) || !Double.isFinite(se[i]) || !(se[i] > 0))
                throw new IOException("Unresolved trend coefficient. Check covariance and slope scales");
            p[i] = twoSided(beta[i] / se[i]);
        }
        double ll = -0.5 * (constant + q);
        if (!Double.isFinite(ll)) throw new IOException("Nonfinite trend log likelihood");
        // The joint Wald statistic for the moderators is the squared projection
        // beyond the intercept. The two-degree chi-square survival is exp(-QM/2).
        double qm = r[1][3] * r[1][3];
        if (size == 3) qm = Math.fma(r[2][3], r[2][3], qm);
        if (!Double.isFinite(qm)) throw new IOException("Nonfinite omnibus trend statistic");
        double qmP = size == 2 ? twoSided(r[1][3]) : Math.exp(-0.5 * qm);
        return new Fit(beta, se, p, ll, q, qm, qmP);
    }

    // The chi-square(1) upper tail at z^2 is the two-sided normal tail at z.
    private static double twoSided(double z) {
        return 2 * Normal.cumulative(Math.abs(z), 0, 1, false, false);
    }
}
