/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.List;
import org.jlinalg.meta.MetaAnalysis;
import org.jlinalg.meta.MetaAnalysisOptions;
import org.jlinalg.stats.Alternative;
import org.jlinalg.stats.StatisticalTests;

/** Pools one to five eligible, independent strata for one collapsing-model comparison. */
final class UkbCollapseMeta {
    private static final double NA = Double.NaN;
    // The exact helper materializes two double arrays indexed by the conditional support.
    private static final long MAX_FISHER_STATES = 1_000_000;

    private UkbCollapseMeta() {}

    record Binary(long caseCarriers, long caseNoncarriers, long controlCarriers, long controlNoncarriers) {}
    record Quantitative(double beta, double se) {}

    /**
     * The binary estimate and limits are odds ratios, with SE on the log-odds scale.
     * Only CMH has a second, continuity-corrected statistic and P value. Quantitative
     * statistics are normal z scores. Q uses K-1 degrees of freedom and I² is a fraction.
     */
    record Result(String method, double estimate, double lower, double upper, double se,
                  double statistic, double p, double adjustedStatistic, double adjustedP,
                  double q, double qP, double iSquared) {}

    static Result binary(List<Binary> strata) {
        checkSize(strata);
        long[][][] tables = new long[strata.size()][][];
        for (int i = 0; i < strata.size(); i++) {
            Binary b = strata.get(i);
            if (b == null) throw new IllegalArgumentException("Missing binary stratum");
            long[][] table = {{b.caseCarriers, b.caseNoncarriers}, {b.controlCarriers, b.controlNoncarriers}};
            long total = 0;
            for (long[] row : table) {
                for (long count : row) {
                    if (count < 0 || count > Integer.MAX_VALUE - total)
                        throw new IllegalArgumentException("Require nonnegative counts and stratum totals up to 2147483647");
                    total += count;
                }
            }
            if (total < 2) throw new IllegalArgumentException("Require at least two observations per stratum");
            tables[i] = table;
        }
        if (tables.length == 1) return fisher(tables[0]);

        var main = StatisticalTests.mantelHaenszel(tables, Alternative.TWO_SIDED, false, 0.95);
        var corrected = StatisticalTests.mantelHaenszel(tables, Alternative.TWO_SIDED, true, 0.95);
        var ci = main.confidenceInterval().orElse(null);
        double odds = main.estimates().get("common odds ratio");
        return new Result("CMH", odds, ci == null ? NA : ci.lower(), ci == null ? NA : ci.upper(),
                ci == null ? NA : logOddsSe(tables), main.statistic(), main.pValue(),
                corrected.statistic(), corrected.pValue(), NA, NA, NA);
    }

    private static Result fisher(long[][] table) {
        long a = table[0][0], b = table[0][1], c = table[1][0], d = table[1][1];
        long states = 1 + Math.min(Math.min(a + b, c + d), Math.min(a + c, b + d));
        if (states > MAX_FISHER_STATES)
            throw new IllegalArgumentException("Fisher conditional support exceeds " + MAX_FISHER_STATES + " states");
        // An immovable margin gives a point mass. Guard against last-bit summation above one.
        double p = states == 1 ? 1 : Math.min(1, StatisticalTests.fisherExactPValue(table, Alternative.TWO_SIDED));
        // The published ENG ptv5pcnt row uses the cross-product estimate and 1.96
        // times the Woolf log-OR SE. The exact test supplies only the two-sided P value.
        double odds = ((double) a * d) / ((double) b * c);
        double se = NA, lower = NA, upper = NA;
        if (a > 0 && b > 0 && c > 0 && d > 0) {
            se = Math.sqrt(1.0 / a + 1.0 / b + 1.0 / c + 1.0 / d);
            lower = odds * Math.exp(-1.96 * se);
            upper = odds * Math.exp(1.96 * se);
        }
        return new Result("FISHER", odds, lower, upper, se, NA, p, NA, NA, NA, NA, NA);
    }

    // StatisticalTests returns the odds-ratio interval but does not expose its
    // log-scale SE. Compute the Robins-Breslow-Greenland SE directly, since
    // exponentiating very wide limits can underflow or overflow.
    private static double logOddsSe(long[][][] tables) {
        double r = 0, s = 0, pr = 0, psQr = 0, qs = 0;
        for (long[][] table : tables) {
            double a = table[0][0], b = table[0][1], c = table[1][0], d = table[1][1];
            double n = a + b + c + d;
            double ri = a * d / n, si = b * c / n;
            double pi = (a + d) / n, qi = (b + c) / n;
            r += ri;
            s += si;
            pr += pi * ri;
            psQr += pi * si + qi * ri;
            qs += qi * si;
        }
        return Math.sqrt(0.5 * (pr / (r * r) + psQr / (r * s) + qs / (s * s)));
    }

    static Result quantitative(List<Quantitative> strata) {
        checkSize(strata);
        int k = strata.size();
        double[] beta = new double[k], se = new double[k];
        double sumWeights = 0;
        for (int i = 0; i < k; i++) {
            Quantitative effect = strata.get(i);
            if (effect == null || !Double.isFinite(effect.beta) || !Double.isFinite(effect.se) || effect.se <= 0)
                throw new IllegalArgumentException("Require finite estimates and finite positive standard errors");
            beta[i] = effect.beta;
            se[i] = effect.se;
            double weight = 1 / (se[i] * se[i]);
            sumWeights += weight;
            if (!(weight > 0) || !Double.isFinite(sumWeights)
                    || (k > 1 && (!Double.isFinite(weight * beta[i]) || (beta[i] != 0 && weight * beta[i] == 0))))
                throw new IllegalArgumentException("Rescale estimates and standard errors to keep inverse-variance weights in range");
        }

        // The minimum-count overload admits a single Wald estimate. Missing inputs
        // were rejected above, so a multi-stratum fit always uses the full family.
        var fit = MetaAnalysis.prepareBatch(beta, se, 1, k, k).fit(MetaAnalysisOptions.fixedEffect());
        double estimate = fit.pooledEffectSizes()[0], error = fit.standardErrors()[0];
        double lower = fit.confidenceLower()[0], upper = fit.confidenceUpper()[0];
        double z = fit.statistics()[0], p = fit.pValues()[0];
        double q = fit.cochranQ()[0], qP = fit.cochranQPValues()[0], iSquared = fit.iSquared()[0] / 100;
        if (!Double.isFinite(estimate) || !(error > 0) || !Double.isFinite(error)
                || !Double.isFinite(lower) || !Double.isFinite(upper) || !Double.isFinite(z) || !Double.isFinite(p)
                || (k > 1 && (!Double.isFinite(q) || !Double.isFinite(qP) || !Double.isFinite(iSquared))))
            throw new IllegalArgumentException("Unstable quantitative fit. Check estimate and standard error scales");
        return new Result(k == 1 ? "WALD" : "IVW", estimate, lower, upper, error, z, p, NA, NA, q, qP, iSquared);
    }

    private static void checkSize(List<?> strata) {
        if (strata == null || strata.isEmpty() || strata.size() > 5)
            throw new IllegalArgumentException("Supply one to five eligible strata");
    }
}
