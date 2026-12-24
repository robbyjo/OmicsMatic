/* SPDX-License-Identifier: GPL-3.0-or-later
 * Variance estimation derived from limma 3.68.5 fitFDist and squeezeVar
 * (Gordon Smyth and Belinda Phipson, GPL >= 2). The corresponding R source
 * is in src/main/resources/org/jlinalg/omics/limma-variance.
 */
package org.jlinalg.differential;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Objects;
import jdistlib.math.PolyGamma;

/** Intensity-dependent, nonrobust limma variance moderation for a common residual df. */
public final class LimmaTrend {
    private LimmaTrend() { }

    /**
     * Equivalent to squeezeVar(var, df, covariate, legacy=TRUE, robust=FALSE)
     * for complete finite features and a single residual df. Each feature
     * receives its own prior variance, even with a constant covariate.
     */
    public static LimmaVarianceModeration.Result squeeze(
            double[] variances, double residualDf, double[] covariate) {
        int n = Objects.requireNonNull(variances, "variances").length;
        if (n < 3 || Objects.requireNonNull(covariate, "covariate").length != n)
            throw new IllegalArgumentException("Supply at least three variances with one covariate per feature");
        if (!Double.isFinite(residualDf) || residualDf <= 1e-15)
            throw new IllegalArgumentException("Supply finite common residual df above 1e-15");
        for (int i = 0; i < n; i++) {
            if (!Double.isFinite(variances[i]) || variances[i] < 0 || !Double.isFinite(covariate[i]))
                throw new IllegalArgumentException("Check variance and intensity at feature " + (i + 1));
        }

        double[] ordered = covariate.clone();
        Arrays.sort(ordered);
        int width = n >= 30 ? 4 : n >= 6 ? 3 : 2;
        int distinct = 1;
        for (int i = 1; i < n && distinct < width; i++)
            if (ordered[i] != ordered[i - 1]) distinct++;
        double[] df = {residualDf};
        if (distinct == 1) {
            var flat = LimmaVarianceModeration.squeezeLegacy(variances, df);
            double[] prior = new double[n];
            Arrays.fill(prior, flat.priorVariances()[0]);
            return new LimmaVarianceModeration.Result(prior, flat.priorDegreesOfFreedom(),
                flat.posteriorVariances(), n, 0, flat.offset(), flat.warnings());
        }

        List<String> warnings = new ArrayList<>();
        double[] sorted = variances.clone();
        Arrays.sort(sorted);
        double median = n % 2 == 1 ? sorted[n / 2] : sorted[n / 2 - 1] / 2 + sorted[n / 2] / 2;
        if (median == 0) {
            warnings.add("More than half of residual variances are exactly zero: eBayes unreliable");
            median = 1;
        } else if (sorted[0] == 0) {
            warnings.add("Zero sample variances detected, have been offset away from zero");
        }
        double floor = median * 1e-5;
        double bias = LimmaVarianceModeration.logMinusDigamma(residualDf / 2);
        double[] e = new double[n];
        int offset = 0;
        for (int i = 0; i < n; i++) {
            if (variances[i] < floor) offset++;
            e[i] = Math.log(Math.max(variances[i], floor)) + bias;
        }

        ExpressionQr qr = new ExpressionQr(naturalSpline(covariate, ordered, distinct, warnings), false);
        double[] residual = e.clone();
        qr.solve(residual, true);
        double excess = Arrays.stream(residual).map(v -> v * v).sum() / (n - qr.rank())
            - PolyGamma.trigamma(residualDf / 2);
        if (!Double.isFinite(excess))
            throw new IllegalArgumentException("Check the scale of variances and residual df");
        double d2 = excess > 0 ? 2 * LimmaVarianceModeration.inverseTrigamma(excess) : Double.POSITIVE_INFINITY;
        // With a trend and infinite prior df, limma retains exp(fitted log variance).
        double correction = excess > 0 ? LimmaVarianceModeration.logMinusDigamma(d2 / 2) : 0;
        double[] prior = new double[n];
        for (int i = 0; i < n; i++) prior[i] = Math.exp(e[i] - residual[i] - correction);
        double[] post = LimmaVarianceModeration.posterior(variances, df, prior, new double[]{d2});
        if (Arrays.stream(prior).anyMatch(v -> !Double.isFinite(v))
                || Arrays.stream(post).anyMatch(v -> !Double.isFinite(v)))
            warnings.add("FAIL2: NO COMPLETE RESULT: check nonfinite trend variances");
        return new LimmaVarianceModeration.Result(prior, d2, post, n, 0, offset, warnings);
    }

    // Same spline space as splines::ns(x, df=width, intercept=TRUE).
    // Type-7 quantiles put zero, one or two knots inside the observed range.
    private static double[][] naturalSpline(double[] x, double[] sorted, int width, List<String> warnings) {
        int n = x.length;
        double left = sorted[0], right = sorted[n - 1], span = right - left;
        if (!Double.isFinite(span)) throw new IllegalArgumentException("Rescale the trend covariate");
        double[][] design = new double[n][width];
        if (width == 2) {
            for (int i = 0; i < n; i++) {
                design[i][0] = 1;
                design[i][1] = (x[i] - left) / span;
            }
            return design;
        }
        int m = width + 2; // Unconstrained cubic B-spline coefficients.
        double[] t = new double[m + 4];
        Arrays.fill(t, 0, 4, left);
        Arrays.fill(t, m, m + 4, right);
        for (int k = 4; k < m; k++) {
            double position = (n - 1) * ((double) (k - 3) / (width - 1));
            int j = (int) position;
            double f = position - j;
            t[k] = sorted[j] == sorted[j + 1] ? sorted[j] : (1 - f) * sorted[j] + f * sorted[j + 1];
        }
        if (t[m - 1] == left || t[4] == right)
            throw new IllegalArgumentException("Problem with covariate: all interior knots match one boundary");
        if (t[4] == left || t[m - 1] == right) {
            // Match R's sequential inward adjustment, including when both boundaries tie.
            if (t[4] == left) t[4] += (t[5] - left) / 8;
            if (t[m - 1] == right) t[m - 1] -= (right - t[m - 2]) / 8;
            warnings.add("shoving 'interior' knots matching boundary knots to inside");
        }
        if (!(t[4] > left && t[m - 1] < right))
            throw new IllegalArgumentException("Insufficient precision for trend knots. Rescale the covariate");

        // Natural endpoints require equal adjacent derivative coefficients.
        // Eliminate the second and penultimate coefficients of the clamped
        // cubic basis. The remaining columns include the constant function.
        double a = 1 / (1 + (t[4] - left) / (t[5] - left));
        double b = 1 / (1 + (right - t[m - 1]) / (right - t[m - 2]));
        double[] basis = new double[m + 3];
        for (int i = 0; i < n; i++) {
            Arrays.fill(basis, 0);
            int interval = 3;
            while (interval < m - 1 && x[i] >= t[interval + 1]) interval++;
            basis[interval] = 1;
            for (int degree = 1; degree <= 3; degree++) {
                for (int j = interval - degree; j <= interval; j++) {
                    double u = basis[j] == 0 ? 0 : (x[i] - t[j]) / (t[j + degree] - t[j]) * basis[j];
                    double v = basis[j + 1] == 0 ? 0 : (t[j + degree + 1] - x[i])
                        / (t[j + degree + 1] - t[j + 1]) * basis[j + 1];
                    basis[j] = u + v;
                }
            }
            double[] row = design[i];
            row[0] = basis[0] + a * basis[1];
            System.arraycopy(basis, 2, row, 1, width - 2);
            row[1] += (1 - a) * basis[1];
            row[width - 2] += (1 - b) * basis[m - 2];
            row[width - 1] = basis[m - 1] + b * basis[m - 2];
        }
        return design;
    }
}
