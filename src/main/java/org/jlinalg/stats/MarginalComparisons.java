/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.util.ArrayList;
import java.util.List;
import jdistlib.T;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.EigenDecomposition;

/** Two-sided all-pairs contrasts of estimates sharing a common denominator df. */
public final class MarginalComparisons {
    private static final double SQRT_TWO = Math.sqrt(2);
    private static final double LOG_TWO = Math.log(2);
    private MarginalComparisons() { }

    /** Zero-based indices in input order. The estimate is means[first] minus means[second]. */
    public record Pair(int first, int second, double estimate, double se, double t, double p,
                       double adjusted, double lower, double upper) { }

    /**
     * The covariance is that of the supplied estimates. All pairs form one family.
     * Tukey uses the studentized range approximation for unequal or correlated
     * estimates. Sidak uses the independent-tests formula. Neither adjustment
     * estimates a joint multivariate t distribution from the covariance.
     * Intervals use the requested adjustment, or pointwise coverage for "none".
     */
    public static List<Pair> compare(double[] means, double[][] covariance, double df, String adjust, double alpha) {
        if (means == null || means.length < 2 || means.length > 512)
            throw new IllegalArgumentException("Supply 2 to 512 means");
        for (double mean : means) if (!Double.isFinite(mean))
            throw new IllegalArgumentException("Means must be finite");
        if (!Double.isFinite(df) || df < 2 || !(alpha > 0 && alpha < 1))
            throw new IllegalArgumentException("Use finite df >= 2 and alpha strictly between 0 and 1");
        if (!"tukey".equals(adjust) && !"sidak".equals(adjust)
                && !"bonferroni".equals(adjust) && !"none".equals(adjust))
            throw new IllegalArgumentException("Choose tukey, sidak, bonferroni or none");

        int n = means.length, pairs = n * (n - 1) / 2;
        // With two means, all four procedures reduce to one Student t test.
        if (pairs == 1) adjust = "none";
        try {
            validateCovariance(covariance, n);
            var range = adjust.equals("tukey") ? new StudentizedRangeTail(n, df) : null;
            double critical = switch (adjust) {
                case "tukey" -> {
                    if (1 - alpha == 1)
                        throw new IllegalArgumentException("Alpha is too small for a Tukey confidence level");
                    yield range.critical(1 - alpha) / SQRT_TWO;
                }
                case "bonferroni" -> T.quantile(alpha / (2 * pairs), df, false, false);
                case "sidak" -> T.quantile(-Math.expm1(Math.log1p(-alpha) / pairs) / 2, df, false, false);
                default -> T.quantile(alpha / 2, df, false, false);
            };
            if (!(critical > 0 && Double.isFinite(critical)))
                throw new IllegalArgumentException("Unresolved critical value for this alpha and df");

            var result = new ArrayList<Pair>(pairs);
            double logPairs = Math.log(pairs);
            for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {
                double cov = covariance[i][j];
                double variance = (covariance[i][i] - cov) + (covariance[j][j] - cov);
                if (!(variance > 0 && Double.isFinite(variance)))
                    throw new IllegalArgumentException("Contrast variance must be positive and finite for " + i + ", " + j);
                double estimate = means[i] - means[j];
                double se = Math.sqrt(variance), t = estimate / se;
                double margin = critical * se, lower = estimate - margin, upper = estimate + margin;
                if (!Double.isFinite(t) || !Double.isFinite(lower) || !Double.isFinite(upper) || !(margin > 0))
                    throw new IllegalArgumentException("Unrepresentable contrast or confidence interval for " + i + ", " + j);

                double logP = t == 0 ? 0 : LOG_TWO + T.cumulative(Math.abs(t), df, false, true);
                if (!(logP <= 0)) throw new IllegalArgumentException("Unresolved two-sided Student t probability");
                double p = Math.exp(logP);
                double adjusted = switch (adjust) {
                    case "tukey" -> {
                        double q = SQRT_TWO * Math.abs(t);
                        if (!Double.isFinite(q)) throw new IllegalArgumentException("Studentized range overflow");
                        yield range.probability(q);
                    }
                    case "bonferroni" -> Math.exp(Math.min(0, logP + logPairs));
                    // Below this threshold even the second term is negligible.
                    // Use the log probability to retain subnormal family tails.
                    case "sidak" -> logP + logPairs < -38 ? Math.exp(logP + logPairs)
                            : -Math.expm1(pairs * Math.log1p(-p));
                    default -> p;
                };
                if (!(adjusted >= 0 && adjusted <= 1))
                    throw new IllegalArgumentException("Unresolved adjusted probability");
                result.add(new Pair(i, j, estimate, se, t, p, adjusted, lower, upper));
            }
            return List.copyOf(result);
        } catch (ArithmeticException | IllegalStateException failure) {
            throw new IllegalArgumentException("Could not resolve marginal comparisons: " + failure.getMessage(), failure);
        }
    }

    private static void validateCovariance(double[][] matrix, int n) {
        if (matrix == null || matrix.length != n)
            throw new IllegalArgumentException("Supply one covariance row per mean");
        double[] sd = new double[n];
        for (int i = 0; i < n; i++) {
            if (matrix[i] == null || matrix[i].length != n)
                throw new IllegalArgumentException("Covariance must be square");
            if (!Double.isFinite(matrix[i][i]) || matrix[i][i] < 0)
                throw new IllegalArgumentException("Variances must be finite and nonnegative");
            sd[i] = Math.sqrt(matrix[i][i]);
        }

        // Scaling by each marginal SD reveals indefinite small-variance blocks
        // even when the largest diagonal entry is many orders of magnitude larger.
        double[][] correlation = new double[n][n];
        boolean diagonal = true;
        for (int i = 0; i < n; i++) {
            correlation[i][i] = sd[i] > 0 ? 1 : 0;
            for (int j = 0; j < i; j++) {
                double c = matrix[i][j];
                if (!Double.isFinite(c) || c != matrix[j][i])
                    throw new IllegalArgumentException("Covariance must be finite and symmetric");
                if (c == 0) continue;
                diagonal = false;
                double r = c / Math.min(sd[i], sd[j]) / Math.max(sd[i], sd[j]);
                if (!(Math.abs(r) <= 1 + 8 * Math.ulp(1.0)))
                    throw new IllegalArgumentException("Covariance exceeds the marginal variance bound");
                correlation[i][j] = correlation[j][i] = r;
            }
        }
        if (!diagonal) {
            var spectrum = new EigenDecomposition(new Array2DRowRealMatrix(correlation, false));
            double tolerance = 64 * n * Math.ulp(1.0);
            for (double eigenvalue : spectrum.getRealEigenvalues())
                if (!Double.isFinite(eigenvalue) || eigenvalue < -tolerance)
                    throw new IllegalArgumentException("Covariance must be positive semidefinite");
        }
    }
}
