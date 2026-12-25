/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;

/** Windhager et al. IMC image QC, using the histogram and score in EBImage 4.52.0 R/otsu.R. */
final class ImcOtsu {
    private static final int LEVELS = 65536;

    private ImcOtsu() {}

    /** Threshold one image channel. A constant channel cannot be split. */
    static double threshold(double[] pixels) {
        if (pixels == null || pixels.length == 0)
            throw new IllegalArgumentException("An IMC channel must contain pixels");
        double min = Double.POSITIVE_INFINITY, max = 0;
        for (double x : pixels) {
            if (!Double.isFinite(x) || x < 0)
                throw new IllegalArgumentException("IMC pixel intensities must be finite and nonnegative");
            min = Math.min(min, x);
            max = Math.max(max, x);
        }
        if (min == max) return Double.NaN;

        // For extreme finite ranges, avoid collapsed breaks and overflow/underflow of the score.
        double span = max - min;
        boolean scale = span < 1e-140 || max > 1e140 || span / LEVELS <= Math.ulp(max);
        double lo = scale ? 0 : min, hi = scale ? 1 : max;
        double step = (hi - lo) / LEVELS;
        double fuzz = 1e-7 * medianWidth(lo, hi, step);
        int[] counts = new int[LEVELS];
        for (double pixel : pixels) {
            double x = scale ? (pixel - min) / span : pixel;
            // hist.default uses right-closed intervals with a small tolerance on the breaks.
            int bin = Math.min(LEVELS - 1, (int) ((x - lo) / step));
            if (bin > 0 && x <= lo + bin * step + fuzz) bin--;
            else if (bin < LEVELS - 1 && x > lo + (bin + 1) * step + fuzz) bin++;
            counts[bin]++;
        }

        Sum total = new Sum(), left = new Sum();
        for (int i = 0; i < LEVELS; i++)
            if (counts[i] != 0) total.add(counts[i] * midpoint(i, lo, hi, step));
        int first = 0, last = 0;
        double best = -1, nLeft = 0;
        for (int i = 0; i < LEVELS; i++) {
            int start = i, count = counts[i];
            double mass = count * midpoint(i, lo, hi, step);
            if (count == 0) {
                // Every empty bin in this gap has the same score. Keep both ends for ties.
                while (i + 1 < LEVELS && counts[i + 1] == 0) i++;
            } else {
                nLeft += count;
                left.add(mass);
            }
            // EBImage includes the current bin in BOTH weighted means.
            double nRight = pixels.length - nLeft + count;
            double right = total.value() + mass - left.value();
            double difference = right / nRight - left.value() / nLeft;
            double score = nLeft * nRight * (difference * difference);
            if (score > best) {
                first = start;
                best = score;
            }
            if (score == best) last = i;
        }
        double t = (midpoint(first, lo, hi, step) + midpoint(last, lo, hi, step)) / 2;
        return scale ? Math.min(Math.nextDown(max), min + span * t) : t;
    }

    private static double midpoint(int bin, double lo, double hi, double step) {
        double upper = bin == LEVELS - 1 ? hi : lo + (bin + 1) * step;
        return (lo + bin * step + upper) / 2;
    }

    private static double medianWidth(double lo, double hi, double step) {
        // Integral and single-precision channels usually have exactly uniform double breaks.
        double unit = Math.ulp(hi);
        if (lo % unit == 0 && step % unit == 0) return step;
        double[] widths = new double[LEVELS];
        double previous = lo;
        for (int i = 0; i < LEVELS; i++) {
            double next = i == LEVELS - 1 ? hi : lo + (i + 1) * step;
            widths[i] = next - previous;
            previous = next;
        }
        Arrays.sort(widths);
        return (widths[LEVELS / 2 - 1] + widths[LEVELS / 2]) / 2;
    }

    /** Compensate accumulated roundoff, as R's cumsum can use extended precision. */
    private static final class Sum {
        private double sum, correction;

        void add(double x) {
            double next = sum + x;
            correction += sum >= x ? (sum - next) + x : (x - next) + sum;
            sum = next;
        }

        double value() { return sum + correction; }
    }
}
