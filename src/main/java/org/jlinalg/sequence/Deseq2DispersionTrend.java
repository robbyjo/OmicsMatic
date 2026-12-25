/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.util.*;
import static jdistlib.math.MathFunctions.lgammafn;
import static jdistlib.math.PolyGamma.digamma;

/**
 * Gene-wise dispersion estimation and mean or parametric trends for DESeq2 1.52.0 VST.
 * Unweighted intercept and one-factor designs only. No MAP shrinkage or outlier refit.
 * See DESeq2 R/core.R and src/DESeq2.cpp for the estimation and stopping rules.
 */
public final class Deseq2DispersionTrend {
    private Deseq2DispersionTrend() {}
    private static final double MIN = 1e-8;
    private static final int MAX_ITER = 100;

    public enum Type { MEAN, PARAMETRIC }

    /** Zero-based matrix row. An all-zero gene has NaN dispersion and no iterations. */
    public record Gene(int row, double baseMean, double dispersion, int iterations, boolean grid) {}
    /** Fitted dispersion = intercept + slope / normalizedMean. For a mean fit slope is zero. */
    public record Fit(Type type, double intercept, double slope, List<Gene> genes) {
        public Fit { genes = List.copyOf(genes); }
    }
    /** The original package would try local regression. The caller must choose how to proceed. */
    public static final class LocalFitRequired extends IllegalArgumentException {
        private static final long serialVersionUID = 1L;
        private LocalFitRequired() { super("Parametric dispersion trend did not converge to a positive curve"); }
    }

    /**
     * Supply one size factor per sample. Use null groups for a blind fit, otherwise
     * use consecutive one-based group codes. Set nsub to zero for a full fit.
     */
    public static Fit fit(int[][] counts, double[] factors, int[] groups, Type type, int nsub) {
        if (type == null || counts == null || counts.length == 0 || factors == null ||
                factors.length < 2 || nsub < 0)
            throw new IllegalArgumentException("Supply a fit type, count rows, replicated samples and a valid subset size");
        int n = factors.length;
        if (groups != null && groups.length != n)
            throw new IllegalArgumentException("Supply one group code per sample");
        int[] index = new int[n], sizes = new int[n];
        double inv = 0;
        int levels = 0;
        for (int j = 0; j < n; j++) {
            if (!(factors[j] > 0 && Double.isFinite(factors[j])))
                throw new IllegalArgumentException("Use finite positive size factors");
            inv += 1 / factors[j];
            int g = groups == null ? 1 : groups[j];
            if (g < 1 || g > n) throw new IllegalArgumentException("Use one-based group codes");
            levels = Math.max(levels,g);
            index[j] = g - 1;
            sizes[g-1]++;
        }
        if (levels >= n || !Double.isFinite(inv))
            throw new IllegalArgumentException("Check replication and size factors");
        for (int i = 0; i < levels; i++)
            if (sizes[i] == 0) throw new IllegalArgumentException("Use consecutive group codes");
        double[] means = new double[counts.length];
        for (int i = 0; i < counts.length; i++) {
            if (counts[i] == null || counts[i].length != n)
                throw new IllegalArgumentException("Count rows must match the sample count");
            double sum = 0, correction = 0;
            for (int j = 0; j < n; j++) {
                int y = counts[i][j];
                if (y < 0) throw new IllegalArgumentException("Counts must be nonnegative");
                double add = y / factors[j] - correction;
                double next = sum + add;
                correction = (next - sum) - add;
                sum = next;
            }
            means[i] = finite(sum / n);
        }
        int[] subset = nsub == 0 ? null : Deseq2Vst.subset(means,nsub);
        int length = subset == null ? counts.length : subset.length;
        var genes = new ArrayList<Gene>(length);
        var estimator = new Estimator(index,Arrays.copyOf(sizes,levels),factors,inv / n);
        boolean usable = false;
        for (int k = 0; k < length; k++) {
            int i = subset == null ? k : subset[k];
            Gene gene = estimator.estimate(i,counts[i],means[i]);
            genes.add(gene);
            usable |= gene.dispersion > 100 * MIN;
        }
        if (!usable)
            throw new IllegalArgumentException("No gene-wise dispersion exceeds 1e-6. Check replication and count variability");
        if (type == Type.PARAMETRIC) return parametric(genes);
        double[] eligible = genes.stream().mapToDouble(Gene::dispersion).filter(d -> d > 10 * MIN).sorted().toArray();
        int trim = (int)(eligible.length * 0.001);
        return new Fit(type,Arrays.stream(eligible,trim,eligible.length-trim).average().orElseThrow(),0,genes);
    }

    private static double finite(double v) {
        if (!Double.isFinite(v)) throw new IllegalArgumentException("Nonfinite dispersion calculation. Check counts and size factors");
        return v;
    }

    /** Reuse sample and group workspaces across rows. */
    private static final class Estimator {
        final int[] group, sizes;
        final double[] factors, mu, sums, squares;
        final double inv, upper;

        Estimator(int[] group, int[] sizes, double[] factors, double inv) {
            this.group = group;
            this.sizes = sizes;
            this.factors = factors;
            this.inv = inv;
            upper = Math.max(10,group.length);
            mu = new double[group.length];
            sums = new double[sizes.length];
            squares = new double[sizes.length];
        }

        Gene estimate(int row, int[] y, double mean) {
            if (mean == 0) return new Gene(row,0,Double.NaN,0,false);
            Arrays.fill(sums,0);
            double ss = 0, rough = 0;
            for (int j = 0; j < y.length; j++) {
                double q = y[j] / factors[j];
                sums[group[j]] += q;
                ss += (q - mean) * (q - mean);
            }
            for (int j = 0; j < y.length; j++) {
                int g = group[j];
                double fitted = sums[g] / sizes[g];
                mu[j] = finite(Math.max(0.5,fitted * factors[j]));
                double m = Math.max(1,fitted);
                double r = y[j] / factors[j] - m;
                rough += (r*r - m) / (m*m);
            }
            double moments = (ss / (y.length - 1) - inv * mean) / (mean * mean);
            double start = bound(Math.min(moments,rough / (y.length - sizes.length)));
            double a = Math.log(start), first = evaluate(y,a,false), lp = first;
            double direction = evaluate(y,a,true), step = 1;
            int iter = 0, accepted = 0;
            while (iter < MAX_ITER) {
                iter++;
                double proposal = a + step * direction;
                if (proposal < -30) step = (-30 - a) / direction;
                if (proposal > 10) step = (10 - a) / direction;
                double next = a + step * direction;
                double trial = evaluate(y,next,false);
                if (trial < lp + step * 1e-4 * (direction * direction)) {
                    step *= 0.5;
                    continue;
                }
                a = next;
                if (trial - lp < 1e-6) {
                    lp = trial;
                    break;
                }
                // Below the search floor DESeq2 retains the previous likelihood
                // for the test of improvement over the initial value.
                if (a < Math.log(MIN / 10)) break;
                lp = trial;
                direction = evaluate(y,a,true);
                step = Math.min(1,step * 1.1);
                if (++accepted % 5 == 0) step *= 0.5;
            }
            double dispersion = lp < first + Math.abs(first) / 1e6 ? start : Math.exp(a);
            boolean grid = (iter == 1 || iter == MAX_ITER) && dispersion > 10 * MIN;
            if (grid) {
                double lo = Math.log(MIN), hi = Math.log(upper), delta = (hi-lo) / 19;
                double best = maximize(y,lo,hi);
                dispersion = Math.exp(maximize(y,best-delta,best+delta));
            }
            return new Gene(row,mean,bound(dispersion),iter,grid);
        }

        private double bound(double x) { return Math.min(upper,Math.max(MIN,finite(x))); }

        private double maximize(int[] y, double lo, double hi) {
            double best = lo, max = Double.NEGATIVE_INFINITY;
            for (int j = 0; j < 20; j++) {
                double a = j == 19 ? hi : lo + j * ((hi-lo) / 19);
                double score = evaluate(y,a,false);
                if (score > max) {
                    max = score;
                    best = a;
                }
            }
            return best;
        }

        // Negative binomial log likelihood up to constants or its log-dispersion score.
        // With group indicators det(X'WX) is the product of group weight sums.
        // An intercept plus treatment contrasts has the same determinant.
        private double evaluate(int[] y, double a, boolean gradient) {
            double alpha = Math.exp(a), size = 1 / alpha;
            double common = gradient ? digamma(size) : lgammafn(size);
            Arrays.fill(sums,0);
            if (gradient) Arrays.fill(squares,0);
            double ll = 0;
            for (int j = 0; j < y.length; j++) {
                double m = mu[j], w = 1 / (1/m + alpha);
                int g = group[j];
                sums[g] += w;
                double log = Math.log(1 + m * alpha);
                if (gradient) {
                    squares[g] += w*w;
                    ll += common + log - m * alpha * (1 / (1 + m * alpha))
                            - (y[j] == 0 ? common : digamma(y[j] + size)) + y[j] * (1 / (m + size));
                } else {
                    ll += (y[j] == 0 ? 0 : lgammafn(y[j] + size) - common)
                            - y[j] * Math.log(m + size) - size * log;
                }
            }
            double cr = 0;
            for (int g = 0; g < sums.length; g++)
                cr += gradient ? squares[g] / sums[g] : -Math.log(sums[g]);
            return finite(gradient ? (ll / (alpha*alpha) + 0.5 * cr) * alpha : ll + 0.5 * cr);
        }
    }

    // Iteratively filter gene-wise estimates, then fit a Gamma GLM with identity
    // link on the retained genes. The GLM working response is the dispersion.
    private static Fit parametric(List<Gene> genes) {
        var keep = new ArrayList<Gene>();
        double a = 0.1, b = 1;
        for (int outer = 0; outer <= 10; outer++) {
            keep.clear();
            for (Gene g : genes) {
                if (!(g.dispersion > 100 * MIN)) continue;
                double r = g.dispersion / (a + b / g.baseMean);
                if (r > 1e-4 && r < 15) keep.add(g);
            }
            if (keep.size() < 2) throw new LocalFitRequired();
            double oldA = a, oldB = b, dev = deviance(keep,a,b);
            boolean converged = false;
            for (int it = 0; it < 25; it++) {
                // Weighted centering avoids subtracting large, nearly equal raw moments.
                double sw = 0, mx = 0, my = 0, xx = 0, xy = 0;
                for (Gene g : keep) {
                    double x = 1 / g.baseMean, y = g.dispersion;
                    double mu = a + b*x, w = 1 / (mu*mu);
                    double dx = x - mx;
                    sw += w;
                    mx += dx * (w / sw);
                    my += (y - my) * (w / sw);
                    xx += w * dx * (x - mx);
                    xy += w * dx * (y - my);
                }
                if (!(xx > 0)) throw new LocalFitRequired();
                double slope = xy / xx, intercept = my - mx*slope;
                double next = deviance(keep,intercept,slope);
                for (int halves = 0; !Double.isFinite(next); halves++) {
                    if (it == 0 || halves >= 25) throw new LocalFitRequired();
                    intercept = (intercept + a) / 2;
                    slope = (slope + b) / 2;
                    next = deviance(keep,intercept,slope);
                }
                a = intercept;
                b = slope;
                if (Math.abs(next-dev) / (0.1 + Math.abs(next)) < 1e-8) {
                    converged = true;
                    break;
                }
                dev = next;
            }
            if (!(a > 0 && b > 0)) throw new LocalFitRequired();
            double da = Math.log(a/oldA), db = Math.log(b/oldB);
            if (converged && da*da + db*db < 1e-6) return new Fit(Type.PARAMETRIC,a,b,genes);
        }
        throw new LocalFitRequired();
    }

    private static double deviance(List<Gene> genes, double a, double b) {
        double sum = 0;
        for (Gene g : genes) {
            double mu = a + b / g.baseMean;
            if (!(mu > 0)) return Double.POSITIVE_INFINITY;
            sum += (g.dispersion - mu) / mu - Math.log(g.dispersion / mu);
        }
        return 2 * sum;
    }
}
