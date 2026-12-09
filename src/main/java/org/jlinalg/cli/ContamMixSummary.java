/* SPDX-License-Identifier: GPL-3.0-or-later
 * Profiles: contamMix output.R (Philip Johnson), coda gelman.diag, R stats density.default. */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import jdistlib.F;

final class ContamMixSummary {
    private ContamMixSummary() {}

    static void write(Path dir, double[][] authentic, double[][] likelihood, double error,
                      List<String> warnings) throws IOException {
        int burn = 1;
        boolean missed = false;
        for (int c = 0; c < authentic.length; c++) {
            int a = crossing(authentic[c]), b = crossing(likelihood[c]);
            missed |= a == 0 || b == 0;
            burn = Math.max(burn, Math.max(a, b));
        }
        if (missed) {
            burn = 1;
            warnings.add("At least one chain never crossed its latter-half median for authenticity or likelihood. Following contamMix, one iteration was discarded. Inspect the trace and run longer chains.");
        }
        double[] samples = Arrays.copyOfRange(authentic[0], burn, authentic[0].length);
        Arrays.sort(samples);
        double mode = Double.NaN, lo = Double.NaN, hi = Double.NaN;
        if (samples.length >= 2) {
            mode = mode(samples);
            lo = quantile(samples, 0.025);
            hi = quantile(samples, 0.975);
        } else warnings.add("Fewer than two post-burn-in samples remain. Mode and interval unavailable. Increase --iterations.");
        var psrf = new double[]{Double.NaN, Double.NaN};
        if (authentic.length > 1) {
            psrf = gelman(authentic);
            if (!Double.isFinite(psrf[1])) warnings.add("Potential scale reduction factors are undefined. Inspect chain variation and run longer chains.");
            else if (psrf[1] > 1.1) warnings.add("Upper 95% potential scale reduction factor exceeds 1.1. Inspect the trace and extend chains before interpreting the interval.");
        } else warnings.add("One chain was requested. Use at least two chains to assess between-chain convergence.");
        try (var out = VariantScoreAnalysis.output(dir, "summary.tsv", "error_rate", "burn_in", "first_chain_samples",
                "authentic_map", "authentic_q025", "authentic_q975", "contamination_map", "contamination_q025",
                "contamination_q975", "gelman_point", "gelman_upper_95")) {
            out.printRecord(error, burn, samples.length, number(mode), number(lo), number(hi), number(1-mode),
                    number(1-hi), number(1-lo), number(psrf[0]), number(psrf[1]));
        }
    }
    private static String number(double x) { return Double.isFinite(x) ? Double.toString(x) : "NA"; }
    private static int crossing(double[] x) {
        double[] tail = Arrays.copyOfRange(x, x.length / 2 - 1, x.length);
        Arrays.sort(tail);
        double median = quantile(tail, 0.5);
        for (int i = 0; i < x.length; i++) if (x[i] > median) return i + 1;
        return 0;
    }
    private static double quantile(double[] sorted, double p) {
        double at = p * (sorted.length - 1);
        int i = (int)at;
        return sorted[i] + (at - i) * (sorted[(int)Math.ceil(at)] - sorted[i]);
    }
    private static double mean(double[] x) { return Arrays.stream(x).average().orElseThrow(); }
    private static double covariance(double[] a, double[] b) {
        double ma = mean(a), mb = mean(b), sum = 0;
        for (int i = 0; i < a.length; i++) sum += (a[i] - ma) * (b[i] - mb);
        return sum / (a.length - 1);
    }
    /** R >=4.4 density(samples,cut=0): linear binning, Gaussian convolution, then interpolation. */
    private static double mode(double[] x) {
        double from = x[0], to = x[x.length - 1];
        if (from == to) return from;
        double sd = Math.sqrt(covariance(x, x));
        double scale = Math.min(sd, (quantile(x, 0.75) - quantile(x, 0.25)) / 1.34);
        if (scale == 0) scale = sd;
        double bw = 0.9 * scale * Math.pow(x.length, -0.2);
        int n = 512;
        double low = from - 4 * bw, high = to + 4 * bw, step = (high - low) / (n - 1);
        double[] bins = new double[n], kernel = new double[n], smoothed = new double[n];
        for (double sample : x) {
            double at = (sample - low) / step;
            int i = (int)at;
            bins[i] += 1 - (at - i);
            if (i + 1 < n) bins[i + 1] += at - i;
        }
        for (int i = 0; i < n; i++) {
            double z = i * step / bw;
            kernel[i] = Math.exp(-0.5 * z * z);
        }
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) smoothed[i] += bins[j] * kernel[Math.abs(i-j)];
        double bestDensity = -1, mode = from;
        for (int i = 0; i < n; i++) {
            double location = from + (to - from) * i / (n - 1);
            double at = (location - low) / step;
            int k = (int)at;
            double density = smoothed[k] + (at - k) * (smoothed[Math.min(k + 1, n - 1)] - smoothed[k]);
            if (density > bestDensity) { bestDensity = density; mode = location; }
        }
        return mode;
    }
    /** Brooks-Gelman point/upper limits as in coda::gelman.diag(autoburnin=TRUE). */
    private static double[] gelman(double[][] x) {
        int m = x.length, n = x[0].length / 2, start = x[0].length - n;
        double[] means = new double[m], squares = new double[m], variances = new double[m];
        for (int c = 0; c < m; c++) {
            double[] tail = Arrays.copyOfRange(x[c], start, x[c].length);
            means[c] = mean(tail);
            squares[c] = means[c]*means[c];
            variances[c] = covariance(tail, tail);
        }
        double w = mean(variances), b = n * covariance(means, means);
        double varW = covariance(variances, variances) / m, varB = 2 * b * b / (m - 1);
        double covWB = ((double)n/m) * (covariance(variances, squares) - 2 * mean(means) * covariance(variances, means));
        double a = (n - 1.0) / n, k = (1 + 1.0 / m) / n;
        double v = a*w + k*b, varV = a*a*varW + k*k*varB + 2*a*k*covWB;
        double dfV = 2*v*v / varV, adjust = (dfV + 3) / (dfV + 1);
        double random = k*b/w, q = F.quantile(0.975, m - 1, 2*w*w/varW, true, false);
        return new double[]{Math.sqrt(adjust * (a + random)), Math.sqrt(adjust * (a + q*random))};
    }
}
