/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.DoubleSummaryStatistics;

/** Segment calls in linear copy-ratio space, following GATK 4.1.9.0 and 4.7.0.0 SimpleCopyRatioCaller. */
final class GatkSegmentCaller {
    private GatkSegmentCaller() {}

    record Result(String[] calls, int initialCount, int retainedCount,
                  double initialMean, double initialSd, double mean, double sd) {}

    private record Estimate(double mean, double sd) {}

    /** Lengths are inclusive genomic spans. A NaN log2 value denotes a segment without observations. */
    static Result call(int[] lengths, double[] log2, double lower, double upper,
                       double outlierZ, double callingZ) {
        if (lengths == null || log2 == null || lengths.length != log2.length)
            throw new IllegalArgumentException("Supply one genomic length per log2 copy ratio");
        if (!(lower >= 0 && lower < upper && Double.isFinite(upper)))
            throw new IllegalArgumentException("Require finite linear copy-ratio bounds with 0 <= lower < upper");
        if (!(outlierZ > 0 && Double.isFinite(outlierZ) && callingZ > 0 && Double.isFinite(callingZ)))
            throw new IllegalArgumentException("Require finite positive outlier and calling Z thresholds");

        int n = lengths.length;
        double[] ratios = new double[n];
        int[] sample = new int[n];
        int initial = 0;
        for (int i = 0; i < n; i++) {
            if (lengths[i] <= 0 || Double.isInfinite(log2[i]))
                throw new IllegalArgumentException("Invalid length or infinite log2 copy ratio at segment " + (i + 1));
            ratios[i] = Math.pow(2, log2[i]);
            if (ratios[i] >= lower && ratios[i] <= upper) sample[initial++] = i;
        }

        Estimate first = estimate(lengths, ratios, sample, initial);
        double radius = first.sd * outlierZ;
        int retained = 0;
        for (int j = 0; j < initial; j++) {
            int i = sample[j];
            if (Math.abs(ratios[i] - first.mean) <= radius) sample[retained++] = i;
        }
        Estimate last = estimate(lengths, ratios, sample, retained);
        double threshold = last.sd * callingZ;
        String[] calls = new String[n];
        for (int i = 0; i < n; i++) {
            // Trimming changes the estimates only. An in-band observation always keeps its neutral call.
            double x = ratios[i];
            double delta = x - last.mean;
            if (x >= lower && x <= upper) calls[i] = "0";
            else if (delta < -threshold) calls[i] = "-";
            else if (delta > threshold) calls[i] = "+";
            else calls[i] = "0"; // Includes unordered comparisons when the ratio or statistics are NaN.
        }
        return new Result(calls, initial, retained, first.mean, first.sd, last.mean, last.sd);
    }

    private static Estimate estimate(int[] lengths, double[] ratios, int[] sample, int count) {
        long bases = 0;
        var weighted = new DoubleSummaryStatistics();
        for (int j = 0; j < count; j++) {
            int i = sample[j];
            bases += lengths[i];
            weighted.accept(lengths[i] * ratios[i]);
        }
        double mean = weighted.getSum() / bases;
        var squares = new DoubleSummaryStatistics();
        for (int j = 0; j < count; j++) {
            int i = sample[j];
            double error = ratios[i] - mean;
            squares.accept(lengths[i] * (error * error));
        }
        // The sample correction uses the number of segments, even for unequal spans.
        // Keep IEEE division for zero and one segment so the caller can report an undefined fit.
        double denominator = (count - 1.0) / count * bases;
        return new Estimate(mean, Math.sqrt(squares.getSum() / denominator));
    }
}
