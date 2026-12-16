/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.List;
import jdistlib.ChiSquare;
import jdistlib.Normal;

/** STEP13 across-site summaries. The study uses half Fisher steps in metafor. */
final class CoTwasMeta {
    private CoTwasMeta() {}

    record Pooled(double beta, double se, double p, double tau2, double q, double qP) {}
    record Combined(Pooled logistic, Pooled linear, int validP, Double stoufferP) {}

    static Combined combine(List<CoTwasFit.Site> sites) {
        int k = sites.size(), valid = 0;
        double[] logOdds = new double[k], variance = new double[k], fisher = new double[k], fisherVar = new double[k];
        double sample = 0, numerator = 0;
        for (int i = 0; i < k; i++) {
            var fit = sites.get(i);
            logOdds[i] = fit.beta();
            variance[i] = fit.se() * fit.se();
            // escalc(measure = "ZPCOR") from the t statistic for Dx in the reverse regression.
            double t = fit.linearBeta() / fit.linearSe();
            double r = t / Math.sqrt(fit.residualDf() + t * t);
            fisher[i] = 0.5 * (Math.log1p(r) - Math.log1p(-r));
            fisherVar[i] = 1.0 / (fit.residualDf() - 1);
            // metap::sumz drops probabilities at the boundaries. Keep LRT direction-free.
            if (fit.lrtP() > 0 && fit.lrtP() < 1) {
                numerator += Math.sqrt(fit.n()) * Normal.quantile(fit.lrtP(), 0, 1, false, false);
                sample += fit.n();
                valid++;
            }
        }
        return new Combined(k < 2 ? null : pool(logOdds, variance), k < 2 ? null : pool(fisher, fisherVar),
                valid, valid < 2 ? null : Normal.cumulative(numerator / Math.sqrt(sample), 0, 1, false, false));
    }

    private record Moments(double mean, double sum, double q, double logLik, double step) {}

    private static Moments moments(double[] y, double[] v, double tau2) {
        double sum = 0, sum2 = 0, sum3 = 0, weighted = 0, logDet = 0;
        for (int i = 0; i < y.length; i++) {
            double w = 1 / (v[i] + tau2);
            sum += w;
            sum2 += w * w;
            sum3 += w * w * w;
            weighted += w * y[i];
            logDet += Math.log(v[i] + tau2);
        }
        double mean = weighted / sum, rss = 0, norm = 0;
        for (int i = 0; i < y.length; i++) {
            double diff = y[i] - mean;
            double scaled = diff / (v[i] + tau2);
            rss += scaled * diff;
            norm += scaled * scaled;
        }
        // For an intercept only, P = diag(w) - w w' / sum(w). Avoid allocating the site matrix.
        double trace = sum - sum2 / sum;
        double traceSquared = sum2 - 2 * sum3 / sum + (sum2 / sum) * (sum2 / sum);
        double step = 0.5 * (norm - trace) / traceSquared;
        if (!Double.isFinite(step) || !(traceSquared > 0) || !Double.isFinite(rss))
            throw new IllegalArgumentException("Unstable meta-analysis. Check site effect sizes and variances");
        return new Moments(mean, sum, rss, -0.5 * (logDet + Math.log(sum) + rss), step);
    }

    private static Pooled pool(double[] y, double[] v) {
        int k = y.length;
        double mean = 0, vbar = 0, ss = 0;
        for (int i = 0; i < k; i++) {
            mean += y[i] / k;
            vbar += v[i] / k;
        }
        for (double yi : y) ss += (yi - mean) * (yi - mean);
        double tau2 = Math.max(0, ss / (k - 1) - vbar);
        Moments fixed = moments(y, v, 0);
        for (int iter = 0; iter < 10000; iter++) {
            double step = moments(y, v, tau2).step;
            if (tau2 == 0 && step < 0) step = 0;
            while (tau2 + step < 0) step /= 2;
            tau2 += step;
            if (Math.abs(step) > 1e-5) continue;
            Moments re = moments(y, v, tau2);
            if (tau2 > 1e-5 && fixed.logLik - re.logLik > Math.pow(Math.ulp(1.0), 0.25)) {
                re = fixed;
                tau2 = 0;
            }
            double se = 1 / Math.sqrt(re.sum);
            return new Pooled(re.mean, se, CoTwasFit.wald(re.mean, se), tau2, fixed.q,
                    ChiSquare.cumulative(fixed.q, k - 1, false, false));
        }
        throw new IllegalArgumentException("REML failed to converge. Review site estimates and their uncertainty");
    }
}
