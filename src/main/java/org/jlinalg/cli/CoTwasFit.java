/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;

import jdistlib.ChiSquare;
import jdistlib.F;
import jdistlib.Normal;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.ArrayRealVector;
import org.apache.commons.math3.linear.QRDecomposition;

/** STEP13 site regressions. Keep predictor scale for the meta-analysis of log odds. */
final class CoTwasFit {
    private CoTwasFit() {}

    record Site(int n, int residualDf, double linearBeta, double linearSe, double linearP,
                double beta, double se, double waldP, double lrt, double lrtP, double pseudoR2) {}
    private record Fit(double[] coefficients, double se, double deviance) {}

    static final class Design {
        private final double[] outcome;
        private final double[][] baseline;
        private final double nullDeviance;
        private final Regression reverse;

        /** Covariates are columns. First is a binary indicator for the second sex level. */
        Design(double[] outcome, double[][] covariates) {
            int n = outcome.length;
            if (n <= covariates.length + 3)
                throw new IllegalArgumentException("Add observations or reduce covariates for Fisher transformation");
            if (Arrays.stream(outcome).distinct().count() != 2)
                throw new IllegalArgumentException("Supply cases and controls at each site");
            this.outcome = outcome;
            baseline = new double[covariates.length + 1][];
            baseline[0] = new double[n];
            Arrays.fill(baseline[0], 1);
            for (int i = 0; i < covariates.length; i++) {
                baseline[i + 1] = covariates[i].clone();
                standardize(baseline[i + 1], "covariate");
            }
            nullDeviance = logistic(baseline, outcome).deviance;
            reverse = new Regression(extend(baseline, outcome), null);
        }

        Site fit(double[] predictor) {
            int n = outcome.length, df = n - baseline.length - 1;
            double[] standardized = predictor.clone();
            double scale = standardize(standardized, "prediction");
            Fit linear = reverse.solve(standardized);
            double diff = linear.coefficients[1] * scale;
            double linearSe = linear.se * Math.sqrt(linear.deviance / df) * scale;
            requirePositive(linearSe);
            double t = diff / linearSe;
            Fit model = logistic(extend(baseline, standardized), outcome);
            double beta = model.coefficients[1] / scale;
            double se = model.se / scale;
            requirePositive(se);
            double lrt = nullDeviance - model.deviance;
            if (lrt < -1e-8 || !Double.isFinite(beta) || !Double.isFinite(t))
                throw new IllegalArgumentException("Unstable nested models. Inspect prediction scale and separation");
            lrt = Math.max(0, lrt);
            return new Site(n, df, diff, linearSe, F.cumulative(t * t, 1, df, false, false),
                    beta, se, wald(beta, se), lrt, ChiSquare.cumulative(lrt, 1, false, false),
                    // rcompanion::nagelkerke returns six significant digits.
                    java.math.BigDecimal.valueOf(Math.expm1(-lrt / n) / Math.expm1(-nullDeviance / n))
                            .round(new java.math.MathContext(6, java.math.RoundingMode.HALF_EVEN)).doubleValue());
        }
    }

    private static void requirePositive(double value) {
        if (!(value > 0) || !Double.isFinite(value))
            throw new IllegalArgumentException("Unstable variance. Check collinearity and data scale");
    }

    static double wald(double beta, double se) {
        return 2 * Normal.cumulative(Math.abs(beta / se), 0, 1, false, false);
    }

    private static double standardize(double[] column, String name) {
        double mean = Arrays.stream(column).average().orElseThrow();
        double ss = 0;
        for (int i = 0; i < column.length; i++) {
            column[i] -= mean;
            ss += column[i] * column[i];
        }
        double scale = Math.sqrt(ss / column.length);
        if (!(scale > 0) || !Double.isFinite(scale))
            throw new IllegalArgumentException("Check constant or extreme " + name + " values");
        for (int i = 0; i < column.length; i++) column[i] /= scale;
        return scale;
    }

    private static double[][] extend(double[][] baseline, double[] term) {
        double[][] x = new double[baseline.length + 1][];
        x[0] = baseline[0];
        x[1] = term;
        System.arraycopy(baseline, 1, x, 2, baseline.length - 1);
        return x;
    }

    /** R's binomial glm.fit initialization, Fisher scoring, final working QR and deviance tolerance. */
    private static Fit logistic(double[][] x, double[] y) {
        int n = y.length;
        double[] eta = new double[n], mu = new double[n], z = new double[n], weights = new double[n];
        for (int i = 0; i < n; i++) {
            mu[i] = (y[i] + 0.5) / 2;
            eta[i] = Math.log(mu[i] / (1 - mu[i]));
        }
        double previous = -2 * n * Math.log(0.75);
        for (int iter = 0; iter < 25; iter++) {
            for (int i = 0; i < n; i++) {
                double variance = mu[i] * (1 - mu[i]);
                weights[i] = Math.sqrt(variance);
                z[i] = weights[i] * (eta[i] + (y[i] - mu[i]) / variance);
            }
            Fit current = new Regression(x, weights).solve(z);
            double deviance = 0;
            boolean separates = true;
            for (int i = 0; i < n; i++) {
                eta[i] = 0;
                for (int j = 0; j < x.length; j++) eta[i] += x[j][i] * current.coefficients[j];
                if ((2 * y[i] - 1) * eta[i] <= 0) separates = false;
                mu[i] = 1 / (1 + Math.exp(-eta[i]));
                if (!(mu[i] > 10 * Math.ulp(1.0) && mu[i] < 1 - 10 * Math.ulp(1.0)))
                    throw new IllegalArgumentException("Extreme fitted probability. Check separation and outliers");
                deviance -= 2 * (y[i] == 1 ? Math.log(mu[i]) : Math.log1p(-mu[i]));
            }
            if (separates)
                throw new IllegalArgumentException("Complete separation. Review outcomes and predictor support");
            if (Math.abs(deviance - previous) < 1e-8 * (0.1 + deviance))
                return new Fit(current.coefficients, current.se, deviance);
            previous = deviance;
        }
        throw new IllegalArgumentException("Logistic fit did not converge. Check separation and covariates");
    }

    private static final class Regression {
        private final QRDecomposition qr;
        private final double[][] columns;
        private final double se;

        Regression(double[][] x, double[] weights) {
            columns = weights == null ? x : null;
            int p = x.length;
            double[][] a = new double[x[0].length][p];
            for (int i = 0; i < a.length; i++)
                for (int j = 0; j < p; j++) a[i][j] = weights == null ? x[j][i] : x[j][i] * weights[i];
            qr = new QRDecomposition(new Array2DRowRealMatrix(a, false), 1e-10);
            if (!qr.getSolver().isNonSingular())
                throw new IllegalArgumentException("Rank-deficient fit. Remove collinear predictors or covariates");
            // Squared norm of row two of inverse(R) gives the unscaled sampling variance.
            var r = qr.getR();
            double[] row = new double[p];
            row[1] = 1 / r.getEntry(1, 1);
            for (int j = 2; j < p; j++) {
                for (int k = 1; k < j; k++) row[j] -= row[k] * r.getEntry(k, j);
                row[j] /= r.getEntry(j, j);
            }
            se = Math.sqrt(Arrays.stream(row).map(v -> v * v).sum());
            requirePositive(se);
        }

        Fit solve(double[] y) {
            double[] b = qr.getSolver().solve(new ArrayRealVector(y, false)).toArray();
            if (columns == null) return new Fit(b, se, Double.NaN);
            double rss = 0;
            for (int i = 0; i < y.length; i++) {
                double residual = y[i];
                for (int j = 0; j < b.length; j++) residual -= columns[j][i] * b[j];
                rss += residual * residual;
            }
            return new Fit(b, se, rss);
        }
    }
}
