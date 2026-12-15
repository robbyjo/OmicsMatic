/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Map;
import java.util.NavigableMap;
import java.util.TreeMap;

/** Read-average quality distribution on the default R 4.4+ stats::density Gaussian grid. */
final class ShortreadNativeDensity {
    private static final int GRID = 512;
    private final NavigableMap<Double, Long> frequencies = new TreeMap<>();
    private long size;

    void add(long qualitySum, int length) {
        if (length > 0) {
            frequencies.merge((double) qualitySum / length, 1L, Long::sum);
            size++;
        }
    }

    private double observation(long index) {
        long past = 0;
        for (var entry : frequencies.entrySet()) {
            past += entry.getValue();
            if (index < past) return entry.getKey();
        }
        throw new IllegalStateException("Quality quantile outside sample");
    }

    private double quantile(double p) {
        double index = (size - 1) * p;
        long left = (long) index;
        double low = observation(left);
        return index == left ? low : low + (index - left) * (observation(left + 1) - low);
    }

    private double bandwidth() {
        double weightedSum = 0;
        for (var entry : frequencies.entrySet()) weightedSum += entry.getKey() * entry.getValue();
        double mean = weightedSum / size;
        double squares = 0;
        for (var entry : frequencies.entrySet()) {
            double difference = entry.getKey() - mean;
            squares += difference * difference * entry.getValue();
        }
        double sd = frequencies.size() == 1 ? 0 : Math.sqrt(squares / (size - 1));
        double scale = Math.min(sd, (quantile(.75) - quantile(.25)) / 1.34);
        if (scale == 0) scale = sd;
        if (scale == 0) scale = Math.abs(frequencies.firstKey());
        if (scale == 0) scale = 1;
        return .9 * scale * Math.pow(size, -.2);
    }

    record Point(double quality, double density) { }

    Point[] estimate() {
        if (size < 2) return new Point[]{new Point(Double.NaN, Double.NaN)};
        double bw = bandwidth();
        double from = frequencies.firstKey() - 3 * bw;
        double to = frequencies.lastKey() + 3 * bw;
        double lower = from - 4 * bw;
        double upper = to + 4 * bw;
        double step = (upper - lower) / (GRID - 1);
        double[] mass = new double[GRID];
        for (Map.Entry<Double, Long> entry : frequencies.entrySet()) {
            double index = (entry.getKey() - lower) / step;
            int left = (int) index;
            double fraction = index - left;
            double weight = (double) entry.getValue() / size;
            mass[left] += (1 - fraction) * weight;
            mass[left + 1] += fraction * weight;
        }
        // The zero-padded FFT in density.default is a symmetric discrete convolution
        // on this small fixed grid. Sum it directly before matching R's interpolation.
        double[] kernel = new double[GRID];
        for (int i = 0; i < GRID; i++) {
            double z = i * step / bw;
            kernel[i] = Math.exp(-.5 * z * z) / (bw * Math.sqrt(2 * Math.PI));
        }
        double[] smooth = new double[GRID];
        for (int i = 0; i < GRID; i++) {
            for (int j = 0; j < GRID; j++) smooth[i] += mass[j] * kernel[Math.abs(i - j)];
        }
        Point[] result = new Point[GRID];
        for (int i = 0; i < GRID; i++) {
            double x = i == GRID - 1 ? to : from + i * ((to - from) / (GRID - 1));
            double index = (x - lower) / step;
            int left = (int) index;
            double y = smooth[left] + (index - left) * (smooth[left + 1] - smooth[left]);
            result[i] = new Point(x, y);
        }
        return result;
    }
}
