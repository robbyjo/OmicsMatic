/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;

/** A single population and LD measure, using the distance conventions of the 3.42 plotters. */
final class PopLdCurve {
    enum Method { MeanBin, MedianBin, PercentileBin, HW }
    record Options(Method method, int shortBin, int longBin, int breakpoint, double percentile) {}
    record Point(long distance, double value, long pairs) {}
    record Fit(double c, long pairs, int iterations, double rss) {}

    private static final class Bin {
        long count;
        double sum;
        final TreeMap<Double,Long> distribution = new TreeMap<>();
    }

    private final Options options;
    private final TreeMap<Long,Bin> shortBins = new TreeMap<>();
    private final TreeMap<Long,Bin> longBins = new TreeMap<>();
    long totalPairs;
    Fit fit;

    PopLdCurve(Options options) { this.options = options; }

    void addSummary(long distance, double sum, long count) throws IOException {
        if (options.method != Method.MeanBin)
            throw new IOException("Six-column mean tables only support MeanBin. Supply OutType 4/5 histograms or PLINK pair values");
        add(distance, sum, 0, count);
    }

    void addValue(long distance, double value, long count) throws IOException {
        add(distance, count * value, value, count);
    }

    private void add(long distance, double sum, double value, long count) throws IOException {
        boolean shortRange = distance < options.breakpoint;
        long width = shortRange ? options.shortBin : options.longBin;
        long coordinate = switch (options.method) {
            case MeanBin -> Math.multiplyExact(Math.addExact(distance / width, 1), width);
            case MedianBin, PercentileBin -> (Math.max(0, distance - 1) / width) * width;
            case HW -> distance;
        };
        Map<Long,Bin> bins = shortRange || options.method == Method.HW ? shortBins : longBins;
        Bin bin = bins.computeIfAbsent(coordinate, ignored -> new Bin());
        bin.count = Math.addExact(bin.count, count);
        totalPairs = Math.addExact(totalPairs, count);
        bin.sum += sum;
        if (options.method != Method.MeanBin) bin.distribution.merge(value, count, Math::addExact);
        if (options.method == Method.HW && totalPairs > 100000)
            throw new IOException("The original Hill–Weir fit supports at most 100000 pairs per population. Select MeanBin or supply a smaller interval");
    }

    List<Point> points(int sampleSize) throws IOException {
        if (totalPairs < 1) throw new IOException("No pairs are available for the requested LD measure. Check the input type and selected population");
        List<Point> rows = new ArrayList<>();
        if (options.method == Method.HW) {
            if (sampleSize < 1) throw new IOException("Hill–Weir needs the original #2SampleSize, or --sample-size for pair data");
            fit = fit(sampleSize);
            for (var entry : shortBins.entrySet()) if (entry.getValue().count > 0)
                rows.add(new Point(entry.getKey(), expectation(entry.getKey(), fit.c, sampleSize), entry.getValue().count));
        } else {
            summarize(shortBins, rows);
            summarize(longBins, rows);
        }
        return rows;
    }

    private void summarize(TreeMap<Long,Bin> bins, List<Point> rows) {
        for (var entry : bins.entrySet()) {
            Bin bin = entry.getValue();
            if (bin.count == 0) {
                rows.add(new Point(entry.getKey(), Double.NaN, 0));
                continue;
            }
            double value = bin.sum / bin.count;
            if (options.method != Method.MeanBin) {
                // Perl uses int(N*p) and the first cumulative weight >= that integer.
                long rank = (long) Math.floor(bin.count * options.percentile);
                long seen = 0;
                for (var item : bin.distribution.entrySet()) {
                    seen += item.getValue();
                    if (seen >= rank) { value = item.getKey(); break; }
                }
            }
            rows.add(new Point(entry.getKey(), value, bin.count));
        }
    }

    static double expectation(long bp, double c, int n) {
        double x = c * bp;
        double denominator = (2 + x) * (11 + x);
        double correction = (3 + x) * (12 + 12 * x + x * x) / (n * denominator);
        return (10 + x) / denominator * (1 + correction);
    }

    /** Equivalent to least squares on the expanded histogram; weights avoid replicating pairs. */
    private double[] sums(double c, int n) {
        double rss = 0, gradient = 0, information = 0;
        double h = c == 0 ? Math.sqrt(Math.ulp(1.0)) : Math.abs(c) * Math.sqrt(Math.ulp(1.0));
        for (var distance : shortBins.entrySet()) {
            long bp = distance.getKey();
            double mean = expectation(bp, c, n);
            double derivative = (expectation(bp, c + h, n) - mean) / h;
            for (var observation : distance.getValue().distribution.entrySet()) {
                long weight = observation.getValue();
                if (weight == 0) continue;
                double residual = observation.getKey() - mean;
                rss += weight * residual * residual;
                gradient += weight * derivative * residual;
                information += weight * derivative * derivative;
            }
        }
        return new double[] {rss, gradient, information};
    }

    private Fit fit(int n) throws IOException {
        double c = 0.1;
        double factor = 1;
        for (int iteration = 0; iteration <= 100; iteration++) {
            double[] cur = sums(c, n);
            if (!(cur[2] > 0) || !Double.isFinite(cur[0] + cur[1] + cur[2]))
                throw new IOException("Singular Hill–Weir gradient. Check informative distances, values and sample size");
            double step = cur[1] / cur[2];
            double explained = step * cur[1];
            if (cur[0] > explained && Math.sqrt(explained / (cur[0] - explained)) <= 1e-5)
                return new Fit(c, totalPairs, iteration, cur[0]);
            if (iteration == 100) break;
            while (factor >= 1.0 / 1024) {
                double next = c + factor * step;
                if (sums(next, n)[0] <= cur[0]) {
                    c = next;
                    break;
                }
                factor /= 2;
            }
            if (factor < 1.0 / 1024) break;
            factor = Math.min(1, 2 * factor);
        }
        throw new IOException("Hill–Weir nonlinear least squares did not converge from C=0.1; inspect the distribution or select MeanBin");
    }
}
