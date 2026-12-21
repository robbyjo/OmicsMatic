/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;

/**
 * One column of log_lik, matching loo 2.10.1 and posterior 1.8.1.
 * See Vehtari et al. (2024), Pareto Smoothed Importance Sampling, JMLR 25(72).
 */
final class LooPsis {
    private LooPsis() {}

    record Point(double elpd, double pLoo, double looic, double k, double nEff, double mcse, int tailLength) {}

    static Point evaluate(double[] logLikelihood, double rEff) throws IOException {
        if (logLikelihood == null || logLikelihood.length < 2)
            throw new IOException("Provide at least two posterior draws for each observation");
        if (!(rEff > 0) || !Double.isFinite(rEff))
            throw new IOException("Relative efficiency must be positive and finite");
        for (double x : logLikelihood)
            if (!Double.isFinite(x)) throw new IOException("Expected finite pointwise log likelihoods");

        int n = logLikelihood.length;
        int tail = (int) Math.ceil(Math.min(0.2 * n, 3 * Math.sqrt(n / rEff)));
        // Order by increasing log ratio. Keeping the likelihoods in the same order
        // makes the pointwise statistics invariant to the original order of draws.
        double[] ll = logLikelihood.clone();
        Arrays.sort(ll);
        double origin = ll[0], peak = ll[n-1];
        if (!Double.isFinite(peak-origin)) throw new IOException("Unrepresentable log likelihood range");
        double[] lw = new double[n];
        for (int i = 0; i < n; i++) lw[i] = origin - ll[n-1-i];
        double k = smooth(lw,tail);

        // The unnormalized log predictive contributions are zero outside the
        // tail because the importance ratio is exactly the reciprocal likelihood.
        double maxContribution = 0;
        for (int i = n-tail; i < n; i++)
            maxContribution = Math.max(maxContribution, (ll[n-1-i]-origin) + lw[i]);
        double maxWeight = lw[n-1];
        double sumL = 0, sumW = 0, sumV = 0;
        for (int i = 0; i < n; i++) {
            double value = ll[n-1-i];
            sumL += Math.exp(value-peak);
            sumW += Math.exp(lw[i]-maxWeight);
            sumV += Math.exp(((value-origin) + lw[i])-maxContribution);
        }
        double logMean = (maxContribution-maxWeight) + (Math.log(sumV) - Math.log(sumW));
        double elpd = origin + logMean;
        double pLoo = (peak-origin) - logMean + Math.log(sumL/n);
        double sumW2 = 0, variance = 0;
        for (int i = 0; i < n; i++) {
            double w = Math.exp(lw[i]-maxWeight)/sumW;
            double v = Math.exp(((ll[n-1-i]-origin) + lw[i])-maxContribution)/sumV;
            // v - w = w * (L / E[L] - 1). This is the relative error in
            // equation (6), without exponentiating the unshifted likelihood.
            sumW2 += w*w;
            variance += (v-w)*(v-w);
        }
        double nEff = rEff / sumW2;
        double mcse = Math.sqrt(Math.log1p(variance / rEff));
        if (!Double.isFinite(-2*elpd) || !Double.isFinite(pLoo)
                || !Double.isFinite(nEff) || !Double.isFinite(mcse))
            throw new IOException("Unrepresentable PSIS result. Check log likelihoods and relative efficiency");
        return new Point(elpd,pLoo,-2*elpd,k,nEff,mcse,tail);
    }

    /** Preserve the raw weights and report infinite k when the tail cannot be fitted. */
    private static double smooth(double[] lw, int tail) throws IOException {
        int start = lw.length-tail;
        if (tail < 5 || -lw[start] < Math.ulp(1.0)/100) return Double.POSITIVE_INFINITY;
        double cutoff = Math.exp(lw[start-1]);
        double[] x = new double[tail];
        for (int j = 0; j < tail; j++) x[j] = Math.exp(lw[start+j])-cutoff;
        // posterior::gpdfit requires a first quartile strictly above the minimum.
        double q = x[(tail+2)/4-1];
        if (!(q > x[0])) return Double.POSITIVE_INFINITY;

        // Zhang and Stephens (2009) profile likelihood grid with prior scale 3.
        int grid = 30 + (int) Math.sqrt(tail);
        double[] theta = new double[grid], logMass = new double[grid];
        double max = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < grid; i++) {
            double t = 1/x[tail-1] + (1-Math.sqrt(grid/(i+0.5)))/3/q;
            theta[i] = t;
            double shape = shape(x,t);
            logMass[i] = tail * (Math.log(-t/shape) - shape - 1);
            max = Math.max(max,logMass[i]);
        }
        if (!Double.isFinite(max)) return Double.POSITIVE_INFINITY;
        double weighted = 0, total = 0;
        for (int i = 0; i < grid; i++) {
            double mass = Math.exp(logMass[i]-max);
            total += mass;
            weighted += mass*theta[i];
        }
        double t = weighted/total;
        double raw = shape(x,t);
        double sigma = -raw/t;
        // Shrink only the shape, after computing the scale from the unshrunk fit.
        double k = (raw*tail + 5.0)/(tail + 10.0);
        if (!Double.isFinite(k)) return Double.POSITIVE_INFINITY;
        if (!(sigma > 0) || !Double.isFinite(sigma))
            throw new IOException("Invalid fitted Pareto scale. Inspect the upper importance ratios");
        for (int j = 0; j < tail; j++) {
            double logSurvival = Math.log1p(-(j+0.5)/tail);
            double excess = k == 0 ? -sigma*logSurvival : sigma*Math.expm1(-k*logSurvival)/k;
            // The largest unsmoothed log weight was shifted to zero.
            lw[start+j] = Math.min(0,Math.log(cutoff+excess));
        }
        return k;
    }

    private static double shape(double[] values, double theta) {
        double sum = 0;
        for (double value : values) sum += Math.log1p(-theta*value);
        return sum/values.length;
    }
}
