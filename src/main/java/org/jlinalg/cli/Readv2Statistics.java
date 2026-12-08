/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;

/** READ 2.1.1 calculates the block jackknife over deletions 0..B-2. */
final class Readv2Statistics {
    private Readv2Statistics() {}
    static double mean(double[] a) {
        double total = 0, correction = 0;
        for (double value : a) {
            double adjusted = value - correction;
            double next = total + adjusted;
            correction = (next - total) - adjusted;
            total = next;
        }
        return total / a.length;
    }
    static double[] normalized(double[] raw, double norm) {
        double[] result = raw.clone();
        for (int i = 0; i < result.length; i++) result[i] /= norm;
        return result;
    }
    static double windowSe(double[] values) throws IOException {
        if (values.length < 2)
            throw new IOException("Window-based standard error requires two covered windows for every reported pair. Check overlap, reduce --window-size or use genome-wide P0");
        double center = mean(values), ss = 0, residual = 0;
        for (double value : values) {
            double diff = value - center;
            ss += diff * diff;
            residual += diff;
        }
        return Math.sqrt(Math.max(0, ss - residual * residual / values.length) / (values.length - 1)) / Math.sqrt(values.length);
    }

    // NumPy contiguous float64 sums use an eight-accumulator leaf and balanced 128-value blocks.
    // For a deletion, every unchanged subtree has one of just two possible input offsets.
    private static final class Sum {
        final double[] data;
        final int start, size;
        final Sum left, right;
        final double unshifted, shifted;
        Sum(double[] data, int start, int size) {
            this.data = data; this.start = start; this.size = size;
            if (size > 128) {
                int mid = (size / 2) & ~7;
                left = new Sum(data, start, mid);
                right = new Sum(data, start + mid, size - mid);
                unshifted = left.unshifted + right.unshifted;
                shifted = left.shifted + right.shifted;
            } else {
                left = right = null;
                unshifted = leaf(data, start, size, Integer.MAX_VALUE);
                shifted = start + size < data.length ? leaf(data, start + 1, size, Integer.MAX_VALUE) : Double.NaN;
            }
        }
        double omit(int at) {
            if (at <= start) return shifted;
            if (at >= start + size) return unshifted;
            return left == null ? leaf(data, start, size, at) : left.omit(at) + right.omit(at);
        }
    }
    private static double item(double[] data, int i, int skip) { return data[i >= skip ? i + 1 : i]; }
    private static double leaf(double[] data, int start, int length, int skip) {
        int end = start + length;
        if (length < 8) {
            double sum = -0.0;
            for (int i = start; i < end; i++) sum += item(data, i, skip);
            return sum;
        }
        double a = item(data,start,skip), b = item(data,start+1,skip), c = item(data,start+2,skip), d = item(data,start+3,skip);
        double e = item(data,start+4,skip), f = item(data,start+5,skip), g = item(data,start+6,skip), h = item(data,start+7,skip);
        int i = start + 8;
        for (; i <= end - 8; i += 8) {
            a += item(data,i,skip); b += item(data,i+1,skip); c += item(data,i+2,skip); d += item(data,i+3,skip);
            e += item(data,i+4,skip); f += item(data,i+5,skip); g += item(data,i+6,skip); h += item(data,i+7,skip);
        }
        double sum = ((a + b) + (c + d)) + ((e + f) + (g + h));
        for (; i < end; i++) sum += item(data, i, skip);
        return sum;
    }
    static double jackknife(double[] x) {
        int n = x.length;
        if (n <= 2) return 0;
        double[] leave = new double[n - 1];
        Sum tree = new Sum(x, 0, n - 1);
        for (int i = 0; i < leave.length; i++) leave[i] = tree.omit(i) / (n - 1);
        double grand = new Sum(leave, 0, leave.length).unshifted / leave.length;
        for (int i = 0; i < leave.length; i++) {
            double residual = leave[i] - grand;
            leave[i] = residual * residual;
        }
        return Math.sqrt(new Sum(leave, 0, leave.length).unshifted * ((n - 1.0) / n));
    }
    record Blocks(double[] p0, long overlap) {}
    static Blocks blocks(Readv2Panel.Sample a, Readv2Panel.Sample b, Readv2Panel.Windows windows) {
        double[] values = new double[windows.ends().length];
        long total = 0;
        int n = 0;
        for (int i = 0; i < windows.ends().length; i++) {
            var counts = a.compare(b, windows.first(i), windows.ends()[i]);
            if (counts.overlapping() == 0) continue;
            values[n++] = counts.p0();
            total += counts.overlapping();
        }
        return new Blocks(Arrays.copyOf(values, n), total);
    }
}
