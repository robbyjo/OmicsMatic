/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import jdistlib.Binomial;
import jdistlib.Gamma;
import jdistlib.Normal;
import jdistlib.rng.RandomEngine;
import org.jlinalg.mrpresso.MrPressoRandom;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Single-vector empirical null using the default priors and sampling modes of bacon 1.18.0. */
final class BaconModel {
    record Settings(int seed, int iterations, int burnin, int bins, double trim, double level) {}
    record Fit(double bias, double inflation) {}

    // Use the project's R set.seed profile for both explicit and distribution-internal draws.
    private static final class Stream extends RandomEngine {
        private static final long serialVersionUID = 1L;
        private final transient MrPressoRandom random;
        Stream(int seed) { random = new MrPressoRandom(seed, MrPressoRandom.Sampling.REJECTION); }
        private Stream(int[] state) { random = new MrPressoRandom(state); }
        @Override public double nextDouble() { return random.uniform(); }
        @Override public double nextGaussian() { return random.standardNormal(); }
        @Override public float nextFloat() { return (int)(nextDouble() * 0x1p24) * 0x1p-24f; }
        @Override public int nextInt() { return (int)(long)(nextDouble() * 0x1p32); }
        @Override public long nextLong() { return ((long)nextInt() << 32) | Integer.toUnsignedLong(nextInt()); }
        @Override public Stream clone() { return new Stream(random.state()); }
    }

    private static final double[] CENTER = {0, 3, -3}, PRECISION = {1000, 100, 100}, MASS = {90, 5, 5};
    private final double[] mean = new double[3], scale = new double[3], mass = new double[3];
    private final double[] n = new double[3], sum = new double[3], squares = new double[3];
    private final Stream random;
    // Match the R 4.6 binomial generator, including its older BTPE acceptance test.
    private final Binomial.RandomState binomial = Binomial.create_random_state(Binomial.BinomialKind.BUGGY_BTPE);
    private final double[] values;
    private final int[] counts;
    private final Settings settings;

    // R quantile(type = 7), with a one-based interpolation index.
    private static double quantile(double[] sorted, double p) {
        double index = 1 + (sorted.length - 1) * p;
        int i = (int)index;
        double f = index - i;
        return f == 0 || sorted[i - 1] == sorted[i] ? sorted[i - 1] : (1 - f) * sorted[i - 1] + f * sorted[i];
    }

    private static VariantScoreAnalysis.Unavailable unusable() {
        return new VariantScoreAnalysis.Unavailable("Unstable empirical null. Check sample size, variation, "
                + "statistic range, binning and trimming before rerunning. See bacon --help");
    }

    BaconModel(double[] z, Settings settings) throws IOException {
        this.settings = settings;
        random = new Stream(settings.seed);
        double[] sorted = z.clone();
        Arrays.sort(sorted);
        double median = quantile(sorted, .5);
        double[] distances = new double[z.length];
        for (int i = 0; i < z.length; i++) distances[i] = Math.abs(z[i] - median);
        Arrays.sort(distances);
        double mad = 1.4826 * quantile(distances, .5);
        if (!(mad > 0 && Double.isFinite(mad))) throw unusable();

        // Original unbinned mode preserves order and never trims.
        int total = z.length;
        if (settings.bins == 0) {
            values = z;
            counts = null;
        } else {
            int bins = settings.bins;
            double lo = quantile(sorted, 1 - settings.trim), hi = quantile(sorted, settings.trim);
            double width = (hi - lo) / bins;
            if (!(width > 0 && Double.isFinite(width))) throw unusable();
            values = new double[bins];
            counts = new int[bins];
            // R hist.default uses right-closed bins with a small tolerance at interior edges.
            int at = 0;
            while (at < sorted.length && sorted[at] <= lo) at++;
            int first = at;
            int end = sorted.length;
            while (end > first && sorted[end - 1] >= hi) end--;
            total = end - first;
            if (total == 0) throw unusable();
            double fuzz = 1e-7 * (bins >= 3 ? width : sorted[end - 1] - sorted[first]);
            double left = lo;
            for (int i = 0; i < bins; i++) {
                double right = i + 1 == bins ? hi : lo + (i + 1) * width;
                if (right <= left) throw unusable();
                values[i] = (left + right) / 2;
                int begin = at;
                while (at < end && sorted[at] <= right + fuzz) at++;
                counts[i] = at - begin;
                left = right;
            }
        }
        double q = Normal.quantile(1 - settings.level / (2.0 * total), 0, 1, false, false);
        if (!Double.isFinite(q * mad)) throw unusable();
        mean[0] = median;
        mean[1] = median - q * mad;
        mean[2] = median + q * mad;
        Arrays.fill(scale, mad);
        for (int i = 0; i < values.length; i++) {
            double fraction = (counts == null ? 1.0 : counts[i]) / total;
            if (values[i] > mean[1]) mass[1] += fraction;
            if (values[i] < mean[2]) mass[2] += fraction;
        }
        mass[0] = 1 - mass[1] - mass[2];
    }

    private void add(int j, int count, double value) {
        n[j] += count;
        sum[j] += count * value;
        squares[j] += count * value * value;
    }

    /**
     * R 4.6.1 on x86 uses a long double running total in rmultinom. A small
     * final component can round the second conditional probability to one,
     * skipping a draw. Retain 64 significant bits for the running total.
     */
    private static final class Probability {
        private double hi, lo;
        void add(double x) {
            double sum = hi + x;
            double delta = sum - hi;
            double error = (hi - (sum - delta)) + (x - delta) + lo;
            hi = sum + error;
            double unit = Math.ulp(hi) / 2048;
            if (hi == Math.scalb(1.0, Math.getExponent(hi)) && error < hi - sum) unit /= 2;
            lo = unit > 0 ? Math.rint((error - (hi - sum)) / unit) * unit : 0;
        }
        double ratio(double x) {
            double q = x / hi;
            double residual = (Math.fma(-q, hi, x) - q * lo) / hi;
            double unit = Math.ulp(q) / 2048;
            if (q == 1 && residual < 0) unit /= 2;
            return unit > 0 ? q + Math.rint(residual / unit) * unit : q;
        }
    }

    private int[] allocateBin(double[] weights, double total, int size) throws IOException {
        if (!(total > 0)) throw unusable();
        var remaining = new Probability();
        for (int j = 0; j < 3; j++) {
            weights[j] /= total;
            remaining.add(weights[j]);
        }
        int[] draw = new int[3];
        for (int j = 0; j < 2 && size > 0; j++) {
            if (weights[j] == 0) continue;
            double p = remaining.ratio(weights[j]);
            if (!(p >= 0) || !Double.isFinite(p)) throw unusable();
            draw[j] = p < 1 ? (int) Binomial.random(size, p, random, binomial) : size;
            size -= draw[j];
            if (size > 0) remaining.add(-weights[j]);
        }
        draw[2] = size;
        return draw;
    }

    private void allocate() throws IOException {
        Arrays.fill(n, 0);
        Arrays.fill(sum, 0);
        Arrays.fill(squares, 0);
        double[] prob = new double[3];
        for (int i = 0; i < values.length; i++) {
            if (counts != null && counts[i] == 0) continue;
            double x = values[i];
            double total = 0;
            for (int j = 0; j < 3; j++) {
                prob[j] = mass[j] * Normal.density(x, mean[j], scale[j], false);
                total += prob[j];
            }
            if (!Double.isFinite(total)) throw unusable();
            if (counts != null) {
                int[] draw = allocateBin(prob, total, counts[i]);
                for (int j = 0; j < 3; j++) if (draw[j] != 0) add(j, draw[j], x);
            } else {
                // Three independent weighted keys, retaining the earliest component on ties.
                int selected = 0;
                double best = -1;
                for (int j = 0; j < 3; j++) {
                    double key = Math.pow(random.nextDouble(), total / (prob[j] + Math.ulp(1.0)));
                    if (key > best) { best = key; selected = j; }
                }
                add(selected, 1, x);
            }
        }
    }

    private void update() throws IOException {
        for (int j = 0; j < 3; j++) {
            double denom = n[j] + PRECISION[j];
            double location = (CENTER[j] * PRECISION[j] + sum[j]) / denom;
            mean[j] = location + Math.sqrt(scale[j] * scale[j] / denom) * random.nextGaussian();
        }
        double total = 0;
        for (int j = 0; j < 3; j++) {
            double d = mean[j] - CENTER[j];
            double rss = squares[j] + mean[j] * (n[j] * mean[j] - 2 * sum[j]);
            double rate = .36 + .5 * PRECISION[j] * d * d + .5 * rss;
            if (!(rate > 0 && Double.isFinite(rate))) throw unusable();
            scale[j] = Math.sqrt(1 / Gamma.random(1.28 + .5 * (n[j] + 1), 1 / rate, random));
            if (!(scale[j] > 0 && Double.isFinite(scale[j]))) throw unusable();
            mass[j] = Gamma.random(n[j] + MASS[j], 1, random);
            total += mass[j];
        }
        for (int j = 0; j < 3; j++) mass[j] /= total;
    }

    Fit estimate(Path dir) throws IOException {
        var bias = new java.util.DoubleSummaryStatistics();
        var inflation = new java.util.DoubleSummaryStatistics();
        try (var trace = output(dir, "trace.tsv", "iteration", "p.0", "p.1", "p.2",
                "mu.0", "mu.1", "mu.2", "sigma.0", "sigma.1", "sigma.2")) {
            for (int i = 0; i < settings.iterations; i++) {
                allocate();
                update();
                trace.printRecord(i + 1, mass[0], mass[1], mass[2], mean[0], mean[1], mean[2],
                        scale[0], scale[1], scale[2]);
                if (i >= settings.burnin) {
                    bias.accept(mean[0]);
                    inflation.accept(scale[0]);
                }
            }
        }
        return new Fit(bias.getAverage(), inflation.getAverage());
    }
}
