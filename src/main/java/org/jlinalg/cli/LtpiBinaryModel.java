/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import jdistlib.Normal;
import org.jlinalg.stats.NumpyRandomState;

/** Numerical branches of LTPI 1.0's framework/ghk_algorithm.py in NumPy draw order. */
final class LtpiBinaryModel {
    record Estimate(double eg, double spread) {}
    static final int SINGLE_DRAWS = 1_000_000;
    private final NumpyRandomState random;
    private final double[] cut, weights;
    private final double[][] lower, u;
    private final double geneticSD, environmentalSD;

    LtpiBinaryModel(double[][] g, double[][] e, double[] prevalence, int draws, long seed) throws IOException {
        random = new NumpyRandomState(seed);
        int n = prevalence.length;
        cut = new double[n];
        double[][] total = new double[n][n];
        for (int i = 0; i < n; i++) {
            cut[i] = Normal.quantile(1 - prevalence[i], 0, 1, true, false);
            if (!Double.isFinite(cut[i])) throw new IOException("Prevalence too extreme to resolve a finite threshold");
            for (int j = 0; j < n; j++) total[i][j] = g[i][j] + e[i][j];
        }
        lower = cholesky(total, "genetic plus environmental");
        geneticSD = cholesky(g, "genetic")[0][0];
        environmentalSD = Math.sqrt(e[0][0]);
        // Reuse the buffers across configurations and both passes.
        int samples = n == 1 ? SINGLE_DRAWS : draws;
        long bytes = 8L * samples * (n == 1 ? 1 : n + 1L);
        Runtime rt = Runtime.getRuntime();
        if (bytes > rt.maxMemory() - rt.totalMemory() + rt.freeMemory() - 8_388_608L)
            throw new IOException("Insufficient heap for " + bytes + " simulation bytes. Increase -Xmx or reduce --nsample for multiple traits");
        u = new double[n][samples];
        weights = new double[n == 1 ? 0 : samples];
    }

    private static double[][] cholesky(double[][] a, String label) throws IOException {
        int n = a.length;
        double[][] l = new double[n][n];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j <= i; j++) {
                double v = a[i][j];
                for (int k = 0; k < j; k++) v -= l[i][k] * l[j][k];
                if (!Double.isFinite(v) || (i == j && v <= 0))
                    throw new IOException("Cannot factor " + label + " covariance. Check trait order and positive definiteness");
                l[i][j] = i == j ? Math.sqrt(v) : v / l[j][j];
            }
        }
        return l;
    }

    Estimate estimate(String key) throws IOException {
        if (cut.length == 1) return single(key.charAt(0));
        double[] shift = new double[cut.length];
        double mass = sample(key, shift);
        // E[S u] = S E[u]. Only the first row of chol(G) contributes to target EG.
        double[] mean = new double[cut.length];
        for (int i = 0; i < mean.length; i++) {
            mean[i] = moment(u[i], false) / mass;
            for (int j = 0; j <= i; j++) shift[i] += lower[i][j] * mean[j];
        }
        double eg = geneticSD * mean[0];
        // G_SE uses a second moment from a fresh simulation with shifted bounds.
        double mass2 = sample(key, shift);
        double spread = geneticSD * Math.sqrt(moment(u[0], true) / mass2);
        return checked(eg, spread);
    }

    private double moment(double[] values, boolean square) {
        double sum = 0;
        for (int i = 0; i < weights.length; i++) {
            double v = values[i];
            sum += weights[i] * (square ? v * v : v);
        }
        return sum;
    }

    private double sample(String key, double[] shift) throws IOException {
        Arrays.fill(weights, 1);
        for (int i = 0; i < cut.length; i++) {
            char status = key.charAt(i);
            for (int s = 0; s < weights.length; s++) {
                double low = 0, high = 1;
                if (status != 'X') {
                    double prior = 0;
                    for (int j = 0; j < i; j++) prior += lower[i][j] * u[j][s];
                    double z = (cut[i] - shift[i] - prior) / lower[i][i];
                    double p = Normal.cumulative(z, 0, 1, true, false);
                    if (status == '1') low = p;
                    else high = p;
                }
                double width = high - low;
                weights[s] *= width;
                double q = low + width * random.uniform();
                if (!(q > 0 && q < 1 && width > 0))
                    throw new IOException("Unresolvable GHK tail for trait " + (i + 1)
                            + ". Check prevalences, covariance scale and conditioning. No draws were clipped");
                u[i][s] = Normal.quantile(q, 0, 1, true, false);
            }
        }
        double mass = 0;
        for (double w : weights) mass += w;
        if (!(mass > 0 && Double.isFinite(mass)))
            throw new IOException("GHK weight sum vanished. Review rare traits and covariance conditioning");
        return mass;
    }

    private Estimate single(char status) throws IOException {
        // The release generates both full normal vectors before applying the case threshold.
        double[] g = u[0];
        for (int i = 0; i < g.length; i++) g[i] = geneticSD * random.normal();
        int count = 0;
        double mean = 0, ss = 0;
        for (double value : g) {
            double liability = value + environmentalSD * random.normal();
            if (status != 'X' && (liability >= cut[0]) != (status == '1')) continue;
            double delta = value - mean;
            mean += delta / ++count;
            ss += delta * (value - mean);
        }
        if (count == 0) throw new IOException("No retained single-trait draws. Check prevalence and variance");
        return checked(mean, Math.sqrt(ss / count));
    }

    private static Estimate checked(double mean, double spread) throws IOException {
        if (!Double.isFinite(mean) || !Double.isFinite(spread))
            throw new IOException("Nonfinite binary estimate. Check covariance and prevalence inputs");
        return new Estimate(mean, spread);
    }
}
