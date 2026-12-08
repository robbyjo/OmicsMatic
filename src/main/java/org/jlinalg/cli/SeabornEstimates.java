/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;

final class SeabornEstimates {
    private SeabornEstimates() {}
    record Point(double x, double y, double weight) {}
    record Curve(double[] x, double[] y, double[] low, double[] high) {}
    private record Fit(double xCenter, double yCenter, double slope) {
        double predict(double x) { return yCenter + (x - xCenter) * slope; }
    }

    static double[] grid(double min, double max, int size) {
        if (!Double.isFinite(min) || !Double.isFinite(max) || min > max)
            throw new IllegalArgumentException("Invalid plot support. Check data scale and clipping limits");
        double step = (max - min) / (size - 1);
        double[] values = new double[size];
        for (int i = 0; i < size; i++) values[i] = min + i * step;
        values[size - 1] = max;
        return values;
    }

    private static Fit fit(List<Point> rows, SeabornBootstrap rng) {
        double mx = 0, my = 0, xx = 0, xy = 0;
        for (int i = 0; i < rows.size(); i++) {
            Point p = rows.get(rng == null ? i : rng.index(rows.size()));
            double dx = p.x - mx, dy = p.y - my;
            mx += dx / (i + 1);
            my += dy / (i + 1);
            xx += dx * (p.x - mx);
            xy += dx * (p.y - my);
        }
        // The singular values of [1, x] determine NumPy pinv's historical cutoff (1e-15).
        // Work with X'X/n. Its determinant is Var(x), including for nearly constant designs.
        double variance = xx / rows.size(), secondMoment = variance + mx * mx;
        double largest = (1 + secondMoment + Math.hypot(1 - secondMoment, 2 * mx)) / 2;
        if (Math.sqrt(Math.max(0,variance)) <= 1e-15 * largest) {
            double vx = secondMoment >= 1 ? mx : largest - secondMoment;
            double vy = secondMoment >= 1 ? largest - 1 : mx;
            double norm = Math.hypot(vx, vy);
            vx /= norm;
            vy /= norm;
            double coefficient = (vx * my + vy * (mx * my + xy / rows.size())) / largest;
            return new Fit(0, coefficient * vx, coefficient * vy);
        }
        return new Fit(mx, my, xy / xx);
    }

    static Curve regression(List<Point> rows, double ci, int boots, long seed) {
        DoubleSummaryStatistics range = rows.stream().mapToDouble(Point::x).summaryStatistics();
        if (rows.size() < 2 || range.getMin() == range.getMax()) return null;
        double[] x = grid(range.getMin(), range.getMax(), 100);
        Fit observed = fit(rows, null);
        double[] y = Arrays.stream(x).map(observed::predict).toArray();
        if (ci == 0) return new Curve(x,y,null,null);
        SeabornBootstrap rng = new SeabornBootstrap(seed);
        Fit[] samples = new Fit[boots];
        for (int i = 0; i < boots; i++) samples[i] = fit(rows, rng);
        double[] low = new double[x.length], high = new double[x.length], predictions = new double[boots];
        double tail = (1 - ci / 100) / 2;
        for (int i = 0; i < x.length; i++) {
            for (int b = 0; b < boots; b++) predictions[b] = samples[b].predict(x[i]);
            Arrays.sort(predictions);
            low[i] = quantile(predictions, tail);
            high[i] = quantile(predictions, 1 - tail);
        }
        return new Curve(x,y,low,high);
    }

    private static double quantile(double[] sorted, double probability) {
        double index = (sorted.length - 1) * probability;
        int left = (int)index, right = (int)Math.ceil(index);
        return sorted[left] + (sorted[right] - sorted[left]) * (index - left);
    }

    record Kernel(double min, double max, double bandwidth, double weight) {}
    static Kernel kernel(List<Point> rows, String method, double adjust, boolean weighted) {
        double total = 0, squares = 0, mean = 0, varianceSum = 0;
        DoubleSummaryStatistics range = new DoubleSummaryStatistics();
        for (Point p : rows) {
            range.accept(p.x);
            double weight = weighted ? p.weight : 1;
            if (weight == 0) continue;
            double delta = p.x - mean;
            total += weight;
            mean += delta * (weight / total);
            varianceSum += weight * delta * (p.x - mean);
            squares += weight * weight;
        }
        double effective = total * total / squares;
        double factor = switch (method) {
            case "scott" -> Math.pow(effective, -0.2);
            case "silverman" -> Math.pow(0.75 * effective, -0.2);
            default -> {
                double value = Double.parseDouble(method);
                if (!Double.isFinite(value) || value <= 0) throw new IllegalArgumentException("Require a positive --bw-method factor, scott, or silverman");
                yield value;
            }
        };
        double bandwidth = Math.sqrt(varianceSum / (total - squares / total)) * factor * adjust;
        return new Kernel(range.getMin(), range.getMax(), bandwidth, total);
    }
    static double[] support(Kernel kernel, double cut, double lower, double upper, int size) {
        return grid(Math.max(kernel.min - cut * kernel.bandwidth, lower),
                    Math.min(kernel.max + cut * kernel.bandwidth, upper), size);
    }
    static Curve density(List<Point> rows, Kernel kernel, double[] x, double mass) {
        double[] y = new double[x.length];
        double normalizer = mass / (kernel.weight * kernel.bandwidth * Math.sqrt(2 * Math.PI));
        for (int i = 0; i < x.length; i++) {
            double sum = 0;
            for (Point p : rows) {
                double distance = (x[i] - p.x) / kernel.bandwidth;
                sum += p.weight * Math.exp(-0.5 * distance * distance);
            }
            y[i] = sum * normalizer;
        }
        return new Curve(x,y,null,null);
    }
}
