/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;

import jdistlib.Poisson;

final class PeakachuScorer {
    private static final int BATCH = 100_000;
    private static final double[] KERNEL = gaussianKernel();

    record Hit(int row, int col, double probability, double signal) {}
    record Result(double[] expected, List<Hit> hits, int candidates, int windows, int singletonBatches) {}

    private PeakachuScorer() {}

    static Result score(PeakachuContact map, PeakachuForest model, int lower, int upper,
                        double minimum) throws IOException {
        int w = model.width;
        lower = Math.max(lower, w + 1);
        upper = Math.min(upper, map.bins - 2 * w);
        if (upper < 0) throw new IOException("Chromosome shorter than the model window");
        int maximum = upper + 2 * w;
        double[] expected = map.expected(maximum);
        var byDistance = new ArrayList<List<Integer>>(upper + 1);
        for (int d = 0; d <= upper; d++) byDistance.add(new ArrayList<>());
        double[] rawCut = new double[upper + 1];
        if (map.weights == null) {
            for (int d = lower; d <= upper; d++) {
                double q = Poisson.quantile(0.99, expected[d], true, false);
                rawCut[d] = Poisson.cumulative(q, expected[d], false, false) < 0.01 ? q : q + 1;
            }
        }
        int candidates = 0;
        for (int x = 0; x < map.bins; x++) {
            for (int k = map.offset[x]; k < map.offset[x+1]; k++) {
                int y = map.columns[k], d = y-x;
                if (d < lower || map.counts[k] <= 0) continue;
                if (d > upper) break;
                boolean keep;
                if (map.weights == null) keep = map.counts[k] >= rawCut[d];
                else {
                    double mean = expected[d] / (map.weights[x] * map.weights[y]);
                    keep = Double.isFinite(mean) && mean > 0 &&
                            Poisson.cumulative(map.counts[k], mean, false, false) < 0.01;
                }
                if (keep) {
                    byDistance.get(d).add(x);
                    candidates++;
                }
            }
        }
        var hits = new ArrayList<Hit>();
        var accepted = new ArrayList<Hit>();
        var window = new Window(w);
        int processed = 0, windows = 0, inBatch = 0, singletonBatches = 0;
        String invalidWindow = null;
        for (int d = lower; d <= upper; d++) {
            for (int x : byDistance.get(d)) {
                int y = x + d;
                if (x >= w && y + w < map.bins && window.extract(map, expected, maximum, x, y)) {
                    windows++;
                    inBatch++;
                    if (window.finiteRange) {
                        double p = model.probability(window.features);
                        if (p > minimum) accepted.add(new Hit(x, y, p, map.at(x,y)));
                    } else invalidWindow = x + "," + y;
                }
                processed++;
                if (processed % BATCH == 0 || processed == candidates) {
                    if (inBatch > 1 && invalidWindow != null)
                        throw new IOException("Constant or nonfinite normalized window at bins " + invalidWindow
                                + "; check the original model version and use score-original for missing-feature handling");
                    if (inBatch > 1) hits.addAll(accepted);
                    if (inBatch == 1) singletonBatches++;
                    accepted.clear();
                    inBatch = 0;
                    invalidWindow = null;
                }
            }
        }
        hits.sort(Comparator.comparingInt(Hit::row).thenComparingInt(Hit::col));
        return new Result(expected, hits, candidates, windows, singletonBatches);
    }

    /** The source applies scipy's sigma=1, radius=4 reflected Gaussian on axes 0 then 1. */
    static final class Window {
        final int w, side;
        final double[] values, smooth;
        final float[] features;
        final int[][] reflected;
        boolean finiteRange;

        Window(int width) {
            w = width;
            side = 2 * w + 1;
            int n = Math.multiplyExact(side, side);
            values = new double[n];
            smooth = new double[n];
            features = new float[n];
            reflected = new int[side][9];
            for (int i = 0; i < side; i++) {
                for (int k = -4; k <= 4; k++) {
                    int j = Math.floorMod(i+k, 2*side);
                    reflected[i][k+4] = j < side ? j : 2*side-1-j;
                }
            }
        }

        boolean extract(PeakachuContact map, double[] expected, int maximum, int x, int y) {
            int nonzero = 0;
            double corner = 0;
            for (int i = 0; i < side; i++) {
                for (int j = 0; j < side; j++) {
                    int r = x+i-w, c = y+j-w;
                    int d = c-r;
                    double value = d <= -2*w || d >= maximum ? 0 : map.at(r,c);
                    if (value != 0) nonzero++;
                    if (i < w && j < w) corner += value;
                    values[i*side+j] = value / expected[Math.abs(d)];
                }
            }
            if (nonzero < values.length*0.1 || corner <= 0 || map.at(x,y)/(corner / ((double) w*w)) <= 0.1)
                return false;
            for (int r = 0; r < side; r++) {
                for (int c = 0; c < side; c++) {
                    double total = 0;
                    for (int k = 0; k < 9; k++) total += KERNEL[k] * values[reflected[r][k]*side+c];
                    smooth[r*side+c] = total;
                }
            }
            double minimum = Double.POSITIVE_INFINITY, maximumValue = Double.NEGATIVE_INFINITY;
            for (int r = 0; r < side; r++) {
                for (int c = 0; c < side; c++) {
                    double total = 0;
                    for (int k = 0; k < 9; k++) total += KERNEL[k] * smooth[r*side+reflected[c][k]];
                    values[r*side+c] = total;
                    minimum = Math.min(total, minimum);
                    maximumValue = Math.max(total, maximumValue);
                }
            }
            finiteRange = maximumValue > minimum && Double.isFinite(maximumValue - minimum);
            if (!finiteRange) return true;
            for (int k = 0; k < values.length; k++)
                features[k] = (float) ((values[k]-minimum) / (maximumValue-minimum));
            return true;
        }
    }

    private static double[] gaussianKernel() {
        double[] weights = new double[9];
        double sum = 0;
        for (int i = -4; i <= 4; i++) {
            weights[i+4] = Math.exp(-0.5*i*i);
            sum += weights[i+4];
        }
        for (int i = 0; i < weights.length; i++) weights[i] /= sum;
        return weights;
    }
}
