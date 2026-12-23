/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import jdistlib.ChiSquare;
import jdistlib.Normal;
import jdistlib.T;
import jdistlib.accelerator.ComputeBackend;
import org.jlinalg.internal.LeastSquaresSolver;
import org.jlinalg.internal.LeastSquaresSolver.Solution;

/** Per-model complete cases and Wald statistics for PheWAS 0.99.6 numeric predictors. */
final class PhewasAssociation {
    private PhewasAssociation() { }

    record Test(String phenotype, String predictor, boolean binary, int total, int cases,
                int missingPredictor, double frequency, double hwe, double hweUpper, Estimate estimate,
                String note) { }
    record Estimate(double beta, double se, double odds, double p) { }

    static Test test(String phenotype, String predictor, double[] outcome, double[] exposure,
                     double[][] covariates, boolean binary, boolean genotype, int minimum,
                     ComputeBackend backend) {
        int n = 0, cases = 0, missing = 0;
        int[] counts = new int[3];
        boolean varyingY = false, varyingX = false;
        double firstY = 0, firstX = 0;
        for (int i = 0; i < outcome.length; i++) {
            if (Double.isNaN(outcome[i])) continue;
            // Count missing predictors before complete-case filtering of covariates.
            if (Double.isNaN(exposure[i])) { missing++; continue; }
            if (incomplete(covariates, i)) continue;
            if (n++ == 0) { firstY = outcome[i]; firstX = exposure[i]; }
            varyingY |= outcome[i] != firstY;
            varyingX |= exposure[i] != firstX;
            if (binary && outcome[i] == 1) cases++;
            if (genotype) counts[(int) exposure[i]]++;
        }
        String issue = "";
        double frequency = Double.NaN, hwe = Double.NaN, upper = Double.NaN;
        Estimate estimate = null;
        if (n < minimum) issue = "insufficient_complete_records";
        else if (!varyingY || !varyingX) issue = "nonvarying_outcome_or_predictor";
        else {
            if (genotype) {
                double a = (2.0 * counts[2] + counts[1]) / (2.0 * n);
                double b = 1 - a;
                frequency = a;
                double stat = term(counts[2], n * a * a) + term(counts[1], 2 * a * b * n)
                        + term(counts[0], n * b * b);
                // phe_as.R calls pchisq(stat, 1) with R's default lower tail.
                hwe = ChiSquare.cumulative(stat, 1, true, false);
                upper = ChiSquare.cumulative(stat, 1, false, false);
            }
            if (binary && (cases < minimum || n - cases < minimum)) issue = "insufficient_cases_or_controls";
            else if (n <= 2 + covariates.length) issue = "no_residual_degrees_of_freedom";
            else {
                try {
                    estimate = fit(outcome, exposure, covariates, binary, n, backend);
                } catch (IllegalArgumentException e) {
                    if (e.getMessage() == null || !e.getMessage().contains("rank deficient")) throw e;
                    issue = "rank_deficient_design";
                } catch (ArithmeticException e) {
                    issue = e.getMessage();
                }
            }
        }
        return new Test(phenotype, predictor, binary, n, cases, missing, frequency, hwe, upper, estimate, issue);
    }

    private static double term(int observed, double expected) {
        double diff = observed - expected;
        return diff * diff / expected;
    }

    private static boolean incomplete(double[][] covariates, int row) {
        for (double[] col : covariates) if (Double.isNaN(col[row])) return true;
        return false;
    }

    private static Estimate fit(double[] outcome, double[] exposure, double[][] covariates,
                                boolean binary, int n, ComputeBackend backend) {
        int k = covariates.length + 2;
        double[] y = new double[n], x = new double[Math.multiplyExact(n, k)];
        for (int i = 0, r = 0; i < outcome.length; i++) {
            if (Double.isNaN(outcome[i]) || Double.isNaN(exposure[i]) || incomplete(covariates, i)) continue;
            y[r] = outcome[i];
            x[r * k] = 1;
            x[r * k + 1] = exposure[i];
            for (int j = 0; j < covariates.length; j++) x[r * k + j + 2] = covariates[j][i];
            r++;
        }
        Solution solution = binary ? logistic(x, y, k, backend)
                : LeastSquaresSolver.solve(x, y, n, k, false, backend);
        double dispersion = 1;
        if (!binary) {
            double rss = 0, sumSquares = 0;
            for (int i = 0; i < n; i++) {
                double error = y[i] - fitted(x, i, solution.coefficients());
                rss += error * error;
                sumSquares += y[i] * y[i];
            }
            if (rss <= 1e-28 * sumSquares) throw new ArithmeticException("numerically_perfect_fit");
            dispersion = rss / (n - k);
        }
        double beta = solution.coefficients()[1];
        double se = Math.sqrt(dispersion * solution.unscaledCovariance()[k + 1]);
        double odds = binary ? Math.exp(beta) : Double.NaN;
        if (!Double.isFinite(beta) || !Double.isFinite(se) || se <= 0
                || (binary && (!Double.isFinite(odds) || odds <= 0)))
            throw new ArithmeticException("invalid_estimate");
        double z = Math.abs(beta / se);
        double p = 2 * (binary ? Normal.cumulative(z, 0, 1, false, false)
                               : T.cumulative(z, n - k, false, false));
        if (!(p >= 0 && p <= 1)) throw new ArithmeticException("invalid_probability");
        return new Estimate(beta, se, odds, p);
    }

    private static double fitted(double[] design, int row, double[] beta) {
        double sum = 0;
        for (int j = 0; j < beta.length; j++) sum += design[row * beta.length + j] * beta[j];
        return sum;
    }

    // Like glm.fit, start at (y + 0.5)/2 and use the final working QR for the Wald SE.
    private static Solution logistic(double[] x, double[] y, int k, ComputeBackend backend) {
        double[] eta = new double[y.length], z = new double[y.length], wx = new double[x.length];
        for (int i = 0; i < y.length; i++) eta[i] = y[i] == 1 ? Math.log(3) : -Math.log(3);
        double previous = -2 * y.length * Math.log(0.75);
        for (int iter = 0; iter < 25; iter++) {
            for (int i = 0; i < y.length; i++) {
                double exp = Math.exp(-Math.abs(eta[i]));
                double small = exp / (1 + exp);
                double mu = eta[i] < 0 ? small : 1 - small;
                double w = Math.sqrt(small * (1 - small));
                z[i] = eta[i] * w + (y[i] - mu) / w;
                for (int j = 0; j < k; j++) wx[i * k + j] = x[i * k + j] * w;
            }
            Solution step = LeastSquaresSolver.solve(wx, z, y.length, k, false, backend);
            double deviance = 0;
            for (int i = 0; i < y.length; i++) {
                eta[i] = fitted(x, i, step.coefficients());
                if (!Double.isFinite(eta[i]) || Math.abs(eta[i]) > 30)
                    throw new ArithmeticException("boundary_probabilities_check_separation");
                deviance += 2 * Math.log1p(Math.exp(y[i] == 1 ? -eta[i] : eta[i]));
            }
            if (Math.abs(deviance - previous) / (0.1 + deviance) < 1e-8) return step;
            previous = deviance;
        }
        throw new ArithmeticException("nonconvergence_check_separation");
    }
}
