/* SPDX-License-Identifier: GPL-3.0-or-later
 * Based on limma 3.68.5 eBayes, classifyTestsF and treat
 * (Gordon Smyth and Davis McCarthy, GPL >= 2). See docs/literature/limma-fit.md.
 */
package org.jlinalg.differential;

import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import jdistlib.ChiSquare;
import jdistlib.F;
import jdistlib.T;
import org.apache.commons.math3.linear.EigenDecomposition;
import org.apache.commons.math3.linear.MatrixUtils;

/** Moderated inference on complete linear models with common residual df. */
public final class LimmaEmpiricalBayes {
    private LimmaEmpiricalBayes() {}

    /** Joint test with uncapped denominator df as in classifyTestsF. */
    public record Joint(int rank, double df, double[] statistic, double[] p, double[] adjusted) {}
    /** Caller-owned arrays in input order. Effect priors, odds and joint tests are null for TREAT. */
    public record Result(LimmaLinearFit.Result fit, double priorDf, double totalDf, double[] prior,
                         double[] posterior, double[][] t, double[][] p, double[][] adjusted,
                         double[] effectPrior, double[][] logOdds, Joint joint, List<String> warnings) {}

    /**
     * Fit all features together, applying BH separately to each complete test family.
     * Pass null for eBayes or a nonnegative absolute effect threshold for TREAT.
     * Specify any intercept and paired subject indicators in the design.
     */
    public static Result fit(double[][] expression, double[][] design, double[][] weights,
                             double[][] contrasts, boolean trend, Double threshold) {
        return fit(expression, design, weights, contrasts, trend, threshold, null);
    }

    /** Fit and moderate a common exchangeable block model, or independent errors for null. */
    public static Result fit(double[][] expression, double[][] design, double[][] weights,
                             double[][] contrasts, boolean trend, Double threshold, LimmaBlock block) {
        if (threshold != null && (!Double.isFinite(threshold) || threshold < 0))
            throw new IllegalArgumentException("TREAT requires a finite nonnegative threshold");
        var fit = LimmaLinearFit.fit(expression, design, weights, contrasts, block);
        int n = expression.length;
        int m = fit.coefficients()[0].length;
        double df = fit.residualDf();
        var moderation = trend && n >= 3
                ? LimmaTrend.squeeze(fit.variances(), df, fit.averages())
                : LimmaVarianceModeration.squeezeLegacy(fit.variances(), new double[]{df});
        if (!moderation.finite())
            throw new IllegalArgumentException("Variance moderation failed. " + String.join(" ", moderation.warnings()));
        double[] prior = moderation.priorVariances();
        double[] post = moderation.posteriorVariances();
        double priorDf = moderation.priorDegreesOfFreedom();
        double total = Math.min(df + priorDf, n * df);
        double[][] t = new double[n][m], p = new double[n][m], adjusted = new double[n][m];
        for (int i = 0; i < n; i++) {
            double sd = Math.sqrt(post[i]);
            requirePositive(sd, "posterior standard deviation for feature " + (i+1));
            for (int j = 0; j < m; j++) {
                double b = fit.coefficients()[i][j];
                double u = fit.unscaled()[i][j];
                requirePositive(u * sd, "moderated standard error");
                if (threshold == null) {
                    t[i][j] = b / u / sd;
                    p[i][j] = 2 * T.cumulative(-Math.abs(t[i][j]), total, true, false);
                } else {
                    double right = (Math.abs(b) - threshold) / (u * sd);
                    double left = (Math.abs(b) + threshold) / (u * sd);
                    t[i][j] = right > 0 ? Math.copySign(right, b) : 0;
                    p[i][j] = T.cumulative(right, total, false, false) + T.cumulative(left, total, false, false);
                }
                if (!Double.isFinite(t[i][j])) throw new IllegalArgumentException("Nonfinite t statistic");
                checkProbability(p[i][j]);
            }
        }
        double[] effectPrior = null;
        double[][] logOdds = null;
        double scale = median(prior);
        if (threshold == null) {
            requirePositive(scale, "median prior variance");
            effectPrior = new double[m];
            logOdds = new double[n][m];
        }
        for (int j = 0; j < m; j++) {
            double[] column = new double[n];
            for (int i = 0; i < n; i++) column[i] = p[i][j];
            double[] q = bh(column);
            for (int i = 0; i < n; i++) adjusted[i][j] = q[i];
            if (threshold != null) continue;
            effectPrior[j] = mixture(t, fit.unscaled(), p, j, total, scale);
            for (int i = 0; i < n; i++) {
                double u = fit.unscaled()[i][j];
                double r = (u * u + effectPrior[j]) / (u * u);
                double square = t[i][j] * t[i][j];
                double kernel = priorDf > 1e6 ? square * (1 - 1 / r) / 2
                        : (1 + total) / 2 * Math.log((square + total) / (square / r + total));
                logOdds[i][j] = Math.log(PROPORTION / (1 - PROPORTION)) - Math.log(r) / 2 + kernel;
                if (!Double.isFinite(logOdds[i][j])) throw new IllegalArgumentException("Nonfinite log odds");
            }
        }
        Joint joint = threshold == null ? joint(t, fit.correlation(), df + priorDf) : null;
        return new Result(fit, priorDf, total, prior, post, t, p, adjusted, effectPrior, logOdds,
                joint, List.copyOf(moderation.warnings()));
    }

    private static final double PROPORTION = 0.01;

    // limma tmixture.vector. Equal df makes the preliminary tail remapping unnecessary.
    private static double mixture(double[][] t, double[][] u, double[][] p, int j, double df, double scale) {
        int n = t.length, target = (int)Math.ceil(PROPORTION * 0.5 * n);
        double frac = Math.max(target / (double)n, PROPORTION);
        Integer[] order = indices(n);
        Arrays.sort(order, Comparator.comparingDouble(i -> -Math.abs(t[i][j])));
        double sum = 0;
        for (int k = 0; k < target; k++) {
            int i = order[k];
            double tail = ((k + 0.5) / n - (1 - frac) * p[i][j]) / frac;
            double v = 0;
            if (tail > p[i][j]) {
                double ratio = t[i][j] / T.quantile(tail / 2, df, false, false);
                v = u[i][j] * u[i][j] * (ratio * ratio - 1);
            }
            sum += Math.min(16 / scale, Math.max(0.01 / scale, v));
        }
        requirePositive(sum / target, "coefficient prior variance");
        return sum / target;
    }

    private static Joint joint(double[][] t, double[][] cor, double df) {
        int n = t.length;
        int rank = 1;
        double[] f = new double[n], p = new double[n];
        if (cor.length == 1) {
            for (int i = 0; i < n; i++) f[i] = t[i][0] * t[i][0];
        } else {
            var eigen = new EigenDecomposition(MatrixUtils.createRealMatrix(cor));
            double max = Arrays.stream(eigen.getRealEigenvalues()).max().orElseThrow();
            requirePositive(max, "leading coefficient correlation eigenvalue");
            rank = 0;
            for (int k = 0; k < cor.length; k++) {
                double value = eigen.getRealEigenvalue(k);
                if (value / max <= 1e-8) continue;
                rank++;
                double[] vector = eigen.getEigenvector(k).toArray();
                for (int i = 0; i < n; i++) {
                    double z = 0;
                    for (int j = 0; j < vector.length; j++) z += vector[j] * t[i][j];
                    f[i] += z * z / value;
                }
            }
        }
        for (int i = 0; i < n; i++) {
            f[i] /= rank;
            if (!Double.isFinite(f[i])) throw new IllegalArgumentException("Nonfinite F statistic");
            p[i] = Double.isInfinite(df) ? ChiSquare.cumulative(f[i] * rank, rank, false, false)
                    : F.cumulative(f[i], rank, df, false, false);
            checkProbability(p[i]);
        }
        return new Joint(rank, df, f, p, bh(p));
    }

    private static double median(double[] values) {
        double[] copy = values.clone();
        Arrays.sort(copy);
        int k = copy.length / 2;
        return copy.length % 2 == 0 ? copy[k-1] / 2 + copy[k] / 2 : copy[k];
    }

    private static Integer[] indices(int n) {
        Integer[] order = new Integer[n];
        Arrays.setAll(order, i -> i);
        return order;
    }

    private static double[] bh(double[] p) {
        int n = p.length;
        double[] q = new double[n];
        Integer[] order = indices(n);
        Arrays.sort(order, Comparator.comparingDouble(i -> p[i]));
        double min = 1;
        for (int i = n-1; i >= 0; i--) {
            min = Math.min(min, (double)n / (i+1) * p[order[i]]);
            q[order[i]] = min;
        }
        return q;
    }

    private static void requirePositive(double v, String name) {
        if (!Double.isFinite(v) || v <= 0) throw new IllegalArgumentException("Check " + name);
    }

    private static void checkProbability(double p) {
        if (!Double.isFinite(p) || p < 0 || p > 1) throw new IllegalArgumentException("Invalid probability");
    }

    public enum Family { SEPARATE, GLOBAL, HIERARCHICAL }

    /** BH-adjusted values, threshold, signed calls and optional Simes screening results. */
    public record Decisions(double[][] adjusted, double cutoff, int[][] calls, double[] screen) {}

    /** limma decideTests on a complete matrix of raw P values with signed effect estimates. */
    public static Decisions decide(double[][] p, double[][] effects, Family family, double alpha, double lfc) {
        int n = p.length;
        if (n == 0 || p[0].length == 0 || effects.length != n || family == null
                || !(alpha >= 0 && alpha <= 1) || !(lfc >= 0) || !Double.isFinite(lfc))
            throw new IllegalArgumentException("Check P and effect matrices, family, alpha and lfc");
        int m = p[0].length;
        for (int i = 0; i < n; i++) {
            if (p[i].length != m || effects[i].length != m)
                throw new IllegalArgumentException("P and effect matrices must have identical dimensions");
            for (int j = 0; j < m; j++) {
                checkProbability(p[i][j]);
                if (!Double.isFinite(effects[i][j])) throw new IllegalArgumentException("Invalid effect");
            }
        }
        double[][] q = new double[n][m];
        double[] screen = null;
        if (family == Family.GLOBAL) {
            double[] all = new double[Math.multiplyExact(n,m)];
            for (int i = 0; i < n; i++) System.arraycopy(p[i],0,all,i*m,m);
            all = bh(all);
            for (int i = 0; i < n; i++) System.arraycopy(all,i*m,q[i],0,m);
        } else if (family == Family.SEPARATE) {
            double[] column = new double[n];
            for (int j = 0; j < m; j++) {
                for (int i = 0; i < n; i++) column[i] = p[i][j];
                double[] adjusted = bh(column);
                for (int i = 0; i < n; i++) q[i][j] = adjusted[i];
            }
        } else {
            // The minimum BH value within each row equals its Simes P.
            double[] simes = new double[n];
            for (int i = 0; i < n; i++) {
                q[i] = bh(p[i]);
                simes[i] = Arrays.stream(q[i]).min().orElseThrow();
            }
            screen = bh(simes);
            int selected = 0;
            for (int i = 0; i < n; i++) {
                if (screen[i] <= alpha) selected++;
                else Arrays.fill(q[i],1);
            }
            alpha *= selected / (double)n;
        }
        int[][] calls = new int[n][m];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < m; j++)
                if (q[i][j] <= alpha && Math.abs(effects[i][j]) >= lfc)
                    calls[i][j] = effects[i][j] < 0 ? -1 : 1;
        return new Decisions(q,alpha,calls,screen);
    }
}
