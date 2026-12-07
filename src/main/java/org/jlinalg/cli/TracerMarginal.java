/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;

/** The 512-point Gaussian marginal used by Tracer's continuous density estimator. */
final class TracerMarginal {
    private static final int GRID = 512;

    record Curve(double[] x, double[] density, double bandwidth) { }

    private TracerMarginal() { }

    static Curve continuous(double[] values) {
        if (values.length < 2) return null;
        double[] sorted = values.clone();
        Arrays.sort(sorted);
        double mean = Arrays.stream(values).average().orElseThrow();
        double squares = 0;
        for (double value : values) {
            double difference = value - mean;
            squares += difference * difference;
        }
        double sd = Math.sqrt(squares / (values.length - 1));
        double q1 = sorted[(int) Math.ceil(values.length * 0.25) - 1];
        double q3 = sorted[(int) Math.ceil(values.length * 0.75) - 1];
        double bandwidth = 1.06 * Math.min(sd, (q3 - q1) / 1.34) * Math.pow(values.length, -0.2);
        if (!(bandwidth > 0) || !Double.isFinite(bandwidth)) return null;
        double lo = (sorted[0] - 3 * bandwidth) - 4 * bandwidth;
        double hi = (sorted[sorted.length - 1] + 3 * bandwidth) + 4 * bandwidth;
        double step = (hi - lo) / (GRID - 1);
        if (!(step > 0) || !Double.isFinite(step)) return null;

        double[] mass = new double[GRID];
        for (double value : values) {
            double position = (value - lo) / step;
            int left = (int) Math.floor(position);
            double rightWeight = position - left;
            if (left >= 0 && left < GRID) mass[left] += (1 - rightWeight) / values.length;
            if (left + 1 >= 0 && left + 1 < GRID) mass[left + 1] += rightWeight / values.length;
        }

        // Tracer uses a doubled, zero-padded grid for convolution. Its kernel spacing
        // differs from its data spacing. The kernel is symmetric, so each of the first
        // 512 ordinates can be calculated directly from the 512 occupied mass bins.
        double kernelStep = 2 * (hi - lo) / (2 * GRID - 1);
        double[] kernel = new double[GRID];
        double normalizer = bandwidth * Math.sqrt(2 * Math.PI);
        double offset = 0;
        for (int i = 0; i < GRID; i++) {
            double z = offset / bandwidth;
            kernel[i] = Math.exp(-0.5 * z * z) / normalizer;
            offset += kernelStep;
        }
        double[] x = new double[GRID], density = new double[GRID];
        double point = lo;
        for (int i = 0; i < GRID; i++) {
            x[i] = point;
            point += step;
            for (int j = 0; j < GRID; j++) density[i] += mass[j] * kernel[Math.abs(i - j)];
            if (!Double.isFinite(density[i])) return null;
        }
        return new Curve(x, density, bandwidth);
    }
}
