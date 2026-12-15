/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/** Unweighted sample summaries and histogram slab geometry in plotting-scale coordinates. */
final class GgdistStats {
    private GgdistStats() {}

    record Interval(double width, double point, double lower, double upper) {}
    record Bin(double lower, double upper, int count, double pdf) {}
    record Slab(double x, double pdf, double cdf) {}
    record Result(List<Interval> intervals, List<Bin> bins, List<Slab> slab) {}
    private record Grid(double[] edges, double[] densityWidths) {}

    static List<Interval> intervals(double[] values, double[] widths) {
        return sortedIntervals(sortedSample(values), widths);
    }

    static Result calculate(double[] values, double[] widths, Double binWidth) {
        double[] sorted = sortedSample(values);
        List<Interval> intervals = sortedIntervals(sorted, widths);
        if (binWidth != null && (!(binWidth > 0) || !Double.isFinite(binWidth))) {
            throw new IllegalArgumentException("Fixed histogram bin width must be positive and finite");
        }
        Grid grid = grid(sorted, binWidth);
        double[] edges = grid.edges();
        int n = sorted.length;
        if (edges[0] > sorted[0] || edges[edges.length - 1] < sorted[n - 1]) {
            throw new IllegalArgumentException("Histogram breaks do not cover all observations");
        }
        double eps = 2 * Math.ulp(1.0);
        for (int i = 1; i < edges.length; i++) {
            eps = Math.min(eps, (edges[i] - edges[i - 1]) / 4);
        }

        List<Bin> bins = new ArrayList<>(edges.length - 1);
        List<Slab> slab = new ArrayList<>();
        int previous = 0;
        for (int i = 0; i < edges.length - 1; i++) {
            double left = edges[i], right = edges[i + 1];
            double middle = (left + right) / 2;
            int throughRight = upperBound(sorted, right);
            int count = throughRight - previous;
            previous = throughRight;
            double pdf = count / grid.densityWidths()[i] / n;
            bins.add(new Bin(left, right, count, pdf));

            double leftCdf = upperBound(sorted, left) / (double) n;
            double midCdf = upperBound(sorted, middle) / (double) n;
            double rightCdf = throughRight / (double) n;
            slab.add(new Slab(left, pdf, leftCdf));
            slab.add(new Slab(left + eps, pdf, leftCdf));
            slab.add(new Slab(middle, pdf, leftCdf));
            slab.add(new Slab(middle, pdf, midCdf));
            slab.add(new Slab(right - eps, pdf, rightCdf));
            slab.add(new Slab(right, pdf, rightCdf));
        }
        return new Result(intervals, List.copyOf(bins), List.copyOf(slab));
    }

    private static double[] sortedSample(double[] values) {
        if (values.length == 0) throw new IllegalArgumentException("A sample needs at least one observation");
        double[] sorted = values.clone();
        for (double x : sorted) {
            if (!Double.isFinite(x)) throw new IllegalArgumentException("Sample contains a nonfinite observation");
        }
        Arrays.sort(sorted);
        return sorted;
    }

    private static List<Interval> sortedIntervals(double[] sorted, double[] widths) {
        List<Interval> intervals = new ArrayList<>(widths.length);
        double median = quantile(sorted, 0.5);
        for (double width : widths) {
            if (!(width >= 0 && width <= 1)) {
                throw new IllegalArgumentException("Central interval widths must be between zero and one");
            }
            intervals.add(new Interval(width, median, quantile(sorted, (1 - width) / 2),
                quantile(sorted, (1 + width) / 2)));
        }
        return List.copyOf(intervals);
    }

    private static double quantile(double[] sorted, double probability) {
        double index = 1 + (sorted.length - 1) * probability;
        int lower = (int) Math.floor(index) - 1, upper = (int) Math.ceil(index) - 1;
        if (sorted[lower] == sorted[upper]) return sorted[lower];
        double fraction = index - Math.floor(index);
        return (1 - fraction) * sorted[lower] + fraction * sorted[upper];
    }

    private static Grid grid(double[] sorted, Double width) {
        double low = sorted[0], high = sorted[sorted.length - 1];
        double range = high - low;
        if (!Double.isFinite(range)) throw new IllegalArgumentException("Histogram range exceeds finite precision");
        double[] edges;
        if (low == high) {
            double radius = sorted.length == 1 && width != null ? width / 2 : 0.5;
            edges = new double[]{low - radius, high + radius};
        } else if (width == null) {
            double mean = Arrays.stream(sorted).average().orElseThrow();
            double variance = Arrays.stream(sorted).map(x -> (x - mean) * (x - mean)).sum() / sorted.length;
            double scott = 3.5 * Math.sqrt(variance) * Math.pow(sorted.length, -1.0 / 3);
            int bins = checkedBinCount(scott > 0 ? Math.ceil(range / scott) : 1);
            double step = range / bins;
            edges = new double[bins + 1];
            for (int i = 0; i < bins; i++) edges[i] = low + i * step;
            edges[bins] = high;
        } else {
            double expansion = positiveRemainder(-range, width) / 2;
            double first = low - expansion, last = high + expansion;
            // seq.int(from, to, by) tolerates roundoff in the estimated step count.
            int bins = checkedBinCount(Math.floor((last - first) / width + 1e-10));
            edges = new double[bins + 1];
            for (int i = 0; i <= bins; i++) edges[i] = Math.min(last, first + i * width);
        }
        double[] widths = new double[edges.length - 1];
        double min = Double.POSITIVE_INFINITY, max = 0;
        for (int i = 0; i < widths.length; i++) {
            widths[i] = edges[i + 1] - edges[i];
            if (!(widths[i] > 0) || !Double.isFinite(widths[i])) {
                throw new IllegalArgumentException("Histogram edges are indistinguishable or nonfinite; rescale the sample");
            }
            min = Math.min(min, widths[i]);
            max = Math.max(max, widths[i]);
        }
        boolean equidistant = max - min < 1e-7 * ((edges[edges.length - 1] - edges[0]) / widths.length);
        if (width == null || !equidistant) return new Grid(edges, widths);
        double shift = positiveRemainder(edges[0], widths[0]);
        if (shift == 0) return new Grid(edges, widths);
        for (int i = 0; i < edges.length; i++) edges[i] -= shift;
        if (edges[edges.length - 1] < high) {
            edges = Arrays.copyOf(edges, edges.length + 1);
            edges[edges.length - 1] = edges[edges.length - 2] + widths[0];
            widths = Arrays.copyOf(widths, widths.length + 1);
            widths[widths.length - 1] = widths[0];
        }
        if (edges.length > 2 && edges[1] <= low) {
            edges = Arrays.copyOfRange(edges, 1, edges.length);
            widths = Arrays.copyOfRange(widths, 1, widths.length);
        }
        return new Grid(edges, widths);
    }

    private static int checkedBinCount(double n) {
        if (!(n >= 1 && n < Integer.MAX_VALUE / 6)) {
            throw new IllegalArgumentException("Invalid histogram bin count; choose a larger bin width");
        }
        return (int) n;
    }

    private static double positiveRemainder(double x, double width) {
        double remainder = x % width;
        return remainder < 0 ? remainder + width : remainder;
    }

    private static int upperBound(double[] sorted, double x) {
        int low = 0, high = sorted.length;
        while (low < high) {
            int middle = (low + high) >>> 1;
            if (sorted[middle] <= x) low = middle + 1;
            else high = middle;
        }
        return low;
    }
}
