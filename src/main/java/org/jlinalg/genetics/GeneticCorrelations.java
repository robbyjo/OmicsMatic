/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.ArrayList;
import java.util.List;
import jdistlib.Normal;
import static org.jlinalg.genetics.GeneticConditional.index;
import static org.jlinalg.genetics.GeneticConditional.validate;

/**
 * Joint first-order uncertainty for all distinct genetic correlations.
 * V indexes the upper triangle of S by row including its diagonal.
 * The result indexes the strict upper triangle by row.
 */
public final class GeneticCorrelations {
    private GeneticCorrelations() {}

    public record Pair(int first, int second, double correlation, double fixedScaleSe) {}
    /** A zero or unresolved SE has no Wald test or interval (NaN). */
    public record Estimate(double value, double se, double z, double p, double lower, double upper) {}

    public static final class Result {
        private final List<Pair> pairs;
        private final double[][] covariance;

        private Result(List<Pair> pairs, double[][] covariance) {
            this.pairs = List.copyOf(pairs);
            this.covariance = covariance;
        }

        public List<Pair> pairs() { return pairs; }
        public double covariance(int i, int j) { return covariance[i][j]; }
        public Estimate estimate(int i) {
            return wald(pairs.get(i).correlation, covariance[i][i]);
        }

        /** Subtract correlations, retaining shared-trait and cross-pair uncertainty. */
        public Estimate difference(int left, int right) {
            if (left == right) throw new IllegalArgumentException("Choose two distinct trait pairs");
            double sum = covariance[left][left] + covariance[right][right];
            double cross = 2 * covariance[left][right];
            return wald(pairs.get(left).correlation - pairs.get(right).correlation,
                    variance(sum - cross, sum + Math.abs(cross)));
        }
    }

    // Only two variances and one off-diagonal moment vary per correlation.
    private record Gradient(int[] positions, double[] derivatives) {
        double product(Gradient b, double[][] v) {
            double sum = 0, magnitude = 0;
            for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) {
                int x = positions[i], y = b.positions[j];
                double term = derivatives[i] * v[Math.min(x,y)][Math.max(x,y)] * b.derivatives[j];
                sum += term;
                magnitude += Math.abs(term);
            }
            if (this == b) return variance(sum, magnitude);
            return finite(sum);
        }
    }

    /**
     * Uses a sparse Jacobian for J V J'. Trait indices are zero based.
     * Requires positive genetic variances and finite symmetric PSD matrices.
     * No smoothing, independent-pairs assumption or sample size is applied.
     */
    public static Result fit(double[][] s, double[][] v) {
        if (s == null || s.length < 2 || s.length > 24)
            throw new IllegalArgumentException("Supply 2 to 24 traits");
        int n = s.length;
        validate(s, n, "S");
        validate(v, n * (n + 1) / 2, "V");
        for (int i = 0; i < n; i++)
            if (s[i][i] <= 0) throw new IllegalArgumentException("S requires positive genetic variances");

        var pairs = new ArrayList<Pair>();
        var gradients = new ArrayList<Gradient>();
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {
            int ij = index(n, i, j);
            double scale = finite(1.0 / Math.sqrt(s[i][i]) / Math.sqrt(s[j][j]));
            double r = finite(s[i][j] * scale);
            pairs.add(new Pair(i, j, r, finite(Math.sqrt(v[ij][ij]) * scale)));
            gradients.add(new Gradient(new int[]{index(n,i,i), ij, index(n,j,j)},
                    new double[]{finite(-0.5*r / s[i][i]), scale, finite(-0.5*r / s[j][j])}));
        }
        int m = pairs.size();
        double[][] covariance = new double[m][m];
        for (int i = 0; i < m; i++) for (int j = i; j >= 0; j--) {
            double c = gradients.get(i).product(gradients.get(j), v);
            // A numerically unresolved variance cannot support cross-covariances.
            if (i != j && (covariance[i][i] == 0 || covariance[j][j] == 0)) c = 0;
            covariance[i][j] = covariance[j][i] = c;
        }
        return new Result(pairs, covariance);
    }

    private static double finite(double x) {
        if (!Double.isFinite(x)) throw new IllegalArgumentException("Nonfinite result. Check S and V scales");
        return x;
    }

    private static double variance(double sum, double magnitude) {
        if (finite(sum) < -1e-12 * finite(magnitude))
            throw new IllegalArgumentException("Negative propagated variance. Check V and trait order");
        return sum <= 64 * Math.ulp(magnitude) ? 0 : sum;
    }

    private static Estimate wald(double value, double variance) {
        if (variance == 0)
            return new Estimate(value, 0, Double.NaN, Double.NaN, Double.NaN, Double.NaN);
        double se = Math.sqrt(variance);
        double z = finite(value / se);
        double p = 2 * Normal.cumulative(-Math.abs(z), 0, 1, true, false);
        double half = 1.959963984540054 * se;
        return new Estimate(value, se, z, finite(p), finite(value - half), finite(value + half));
    }
}
