/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.Arrays;
import java.util.Locale;

/** Published cisTopic specificity scoring and distribution thresholds for a fitted topic model. */
public final class TopicBinarization {
    private TopicBinarization() { }

    public enum Method {
        OTSU, YEN, LI, NTOP;

        public static Method parse(String name) {
            try { return valueOf(name.toUpperCase(Locale.ROOT)); }
            catch (IllegalArgumentException failure) {
                throw new IllegalArgumentException("Choose otsu, yen, li or ntop for --method");
            }
        }
    }

    /** Transform one feature's vector over topics using its mean log probability. */
    public static void smooth(double[] probabilities) {
        double sumLog = 0;
        for (double p : probabilities) {
            if (p < 0 || !Double.isFinite(p))
                throw new IllegalArgumentException("Topic specificity smoothing requires nonnegative finite probabilities");
            sumLog += Math.log(p + 1e-100);
        }
        double meanLog = sumLog / probabilities.length;
        for (int i = 0; i < probabilities.length; i++)
            probabilities[i] *= Math.log(probabilities[i] + 1e-100) - meanLog;
    }

    public record Selection(double threshold, int[] members) { }

    /** Calculate a threshold on the unit interval. Returned indices refer to the original feature order. */
    public static Selection select(double[] scores, Method method, int bins, int ntop) {
        if (scores.length == 0) throw new IllegalArgumentException("A topic contains no features");
        if (bins < 2) throw new IllegalArgumentException("At least two histogram bins are required");
        double min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;
        for (double value : scores) {
            if (!Double.isFinite(value)) throw new IllegalArgumentException("Topic scores must be finite");
            min = Math.min(min, value);
            max = Math.max(max, value);
        }
        if (max == min) throw new IllegalArgumentException("A constant topic cannot be rescaled to the unit interval");
        double[] normalized = new double[scores.length];
        for (int i = 0; i < scores.length; i++) normalized[i] = (scores[i] - min) / (max - min);
        double threshold = switch (method) {
            case OTSU, YEN -> histogramThreshold(normalized, method, bins);
            case LI -> liThreshold(normalized, bins);
            case NTOP -> {
                if (ntop < 0 || ntop >= scores.length)
                    throw new IllegalArgumentException("Choose --ntop between 0 and the number of features minus one");
                double[] sorted = normalized.clone();
                Arrays.sort(sorted);
                yield sorted[sorted.length - ntop - 1];
            }
        };
        int[] members = new int[scores.length];
        int n = 0;
        for (int i = 0; i < scores.length; i++) if (normalized[i] > threshold) members[n++] = i;
        return new Selection(threshold, Arrays.copyOf(members, n));
    }

    private static double histogramThreshold(double[] values, Method method, int bins) {
        int[] histogram = new int[bins];
        for (double value : values) histogram[binIndex(value, bins)]++;
        long totalMoment = 0;
        double totalSquared = 0;
        for (int i = 0; i < bins; i++) {
            totalMoment += (long) i * histogram[i];
            totalSquared += (double) histogram[i] * histogram[i];
        }
        int left = 0, bestBin = 0;
        long leftMoment = 0;
        double leftSquared = 0, best = Double.NEGATIVE_INFINITY;
        for (int i = 0; i < bins - 1; i++) {
            int count = histogram[i];
            left += count;
            int right = values.length - left;
            leftMoment += (long) i * count;
            leftSquared += (double) count * count;
            if (left == 0 || right == 0) continue;
            double criterion;
            if (method == Method.OTSU) {
                double difference = (double) leftMoment / left - (double)(totalMoment - leftMoment) / right;
                criterion = (double) left * right * difference * difference;
            } else {
                // Sum of the two classes' order-two Renyi entropies.
                criterion = 2 * (Math.log(left) + Math.log(right)) - Math.log(leftSquared) - Math.log(totalSquared - leftSquared);
            }
            if (criterion > best) { best = criterion; bestBin = i; }
        }
        return (bestBin + .5) / bins;
    }

    private static double liThreshold(double[] values, int bins) {
        int[] frequencies = new int[bins];
        for (double value : values) frequencies[binIndex(value, bins)]++;
        double[] centers = new double[bins], moments = new double[bins];
        double width = 1.0 / bins;
        for (int i = 0; i < bins; i++) {
            double upper = i == bins - 1 ? 1.0 : (i + 1) * width;
            centers[i] = (i * width + upper) * .5;
            moments[i] = frequencies[i] * centers[i];
        }
        double best = Double.POSITIVE_INFINITY, threshold = .01;
        int split = 0, count = 0;
        for (int step = 1; step < 99; step++) {
            double candidate = .01 + (step - 1) * .01;
            while (split < bins && centers[split] <= candidate) count += frequencies[split++];
            if (count == 0 || count == values.length) continue;
            // Each candidate splits the histogram into two arrays. Reusing a running sum or
            // subtracting from a total changes the first minimum on tied entropy plateaus.
            double low = pairwiseMoment(moments, 0, split);
            double high = pairwiseMoment(moments, split, bins);
            double crossEntropy = -low * Math.log(low / count) - high * Math.log(high / (values.length - count));
            if (crossEntropy < best) { best = crossEntropy; threshold = candidate; }
        }
        return threshold;
    }

    /** NumPy histogram uses explicitly rounded equally spaced edges and includes the final right edge. */
    private static int binIndex(double value, int bins) {
        int i = Math.min((int)(value * bins), bins - 1);
        double width = 1.0 / bins;
        if (i > 0 && value < i * width) return i - 1;
        if (i + 1 < bins && value >= (i + 1) * width) return i + 1;
        return i;
    }

    /** Contiguous NumPy float64 reductions use eight lanes and a pairwise tree for larger inputs. */
    private static double pairwiseMoment(double[] values, int from, int to) {
        int length = to - from;
        if (length < 8) {
            double sum = -0.0;
            for (int i = from; i < to; i++) sum += values[i];
            return sum;
        }
        if (length > 128) {
            int split = from + (length / 2 / 8) * 8;
            return pairwiseMoment(values, from, split) + pairwiseMoment(values, split, to);
        }
        double[] lanes = Arrays.copyOfRange(values, from, from + 8);
        int i = from + 8;
        for (; i + 8 <= to; i += 8)
            for (int lane = 0; lane < 8; lane++) lanes[lane] += values[i + lane];
        double sum = ((lanes[0] + lanes[1]) + (lanes[2] + lanes[3]))
                   + ((lanes[4] + lanes[5]) + (lanes[6] + lanes[7]));
        for (; i < to; i++) sum += values[i];
        return sum;
    }
}
