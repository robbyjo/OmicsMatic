/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import java.util.List;
import java.util.Objects;

/** Categorical neighbourhood annotation from the existing sparse, per-label count matrix. */
final class MilopyAnnotation {
    private MilopyAnnotation() {}

    record Result(MilopyCounts.Result counts, long[] labeledMemberships, int[] winnerIndices,
                  double[] winnerFractions, boolean sparseDivision, boolean singlePrecision) {
        List<String> labels() {
            return counts.samples();
        }

        /** An absent count occupies no storage, including in an empty neighbourhood. */
        double fraction(int neighborhood, int label) {
            Objects.checkIndex(neighborhood, labeledMemberships.length);
            Objects.checkIndex(label, labels().size());
            long total = labeledMemberships[neighborhood];
            if (total == 0) return sparseDivision ? 0.0 : Double.NaN;
            int loc = Arrays.binarySearch(counts.sampleIndices(), counts.rowOffsets()[neighborhood],
                    counts.rowOffsets()[neighborhood + 1], label);
            return loc < 0 ? 0.0 : proportion(counts.counts()[loc], total, sparseDivision, singlePrecision);
        }
    }

    static Result fromCounts(String edition, MilopyCounts.Result counts) {
        return fromCounts(edition, "0.0.999".equals(edition) ? "1.8.1" : "1.11.4", counts);
    }

    static Result fromCounts(String edition, String scipyVersion, MilopyCounts.Result counts) {
        return fromCounts(edition, scipyVersion, "integer", counts);
    }

    static Result fromCounts(String edition, String scipyVersion, String dtype, MilopyCounts.Result counts) {
        if (!"0.0.999".equals(edition) && !"0.1.1".equals(edition)) {
            throw new IllegalArgumentException("milopy edition must be 0.0.999 or 0.1.1");
        }
        boolean sparseDivision = "1.11.4".equals(scipyVersion);
        if (!sparseDivision && !"1.8.1".equals(scipyVersion) && !"1.10.1".equals(scipyVersion)) {
            throw new IllegalArgumentException("Choose the SciPy annotation profile 1.8.1, 1.10.1, or 1.11.4");
        }
        if (sparseDivision && "0.0.999".equals(edition)) {
            throw new IllegalArgumentException("milopy 0.0.999 cannot read the sparse ratio returned by SciPy 1.11.4. "
                    + "Use --scipy-version 1.8.1 or 1.10.1");
        }
        long exactLimit = switch (dtype) {
            case "integer" -> Long.MAX_VALUE;
            case "float32" -> 1L << 24;
            case "float64" -> 1L << 53;
            default -> throw new IllegalArgumentException("Membership dtype must be integer, float32, or float64");
        };
        boolean singlePrecision = "float32".equals(dtype);
        int rows = counts.rowOffsets().length - 1;
        if (rows > 0 && counts.samples().isEmpty()) {
            throw new IllegalArgumentException("Annotation has no categories; supply a nonmissing label or declared levels");
        }
        long[] totals = new long[rows];
        int[] winners = new int[rows];
        double[] maxima = new double[rows];
        for (int row = 0; row < rows; row++) {
            int start = counts.rowOffsets()[row], end = counts.rowOffsets()[row + 1];
            for (int i = start; i < end; i++) totals[row] = Math.addExact(totals[row], counts.counts()[i]);
            if (totals[row] > exactLimit) {
                throw new IllegalArgumentException("Neighbourhood " + row + " exceeds the exact integer range of "
                        + dtype + ". Use the original typed membership matrix to reproduce accumulation order");
            }
            if (totals[row] == 0) {
                // Older SciPy used dense 0/0. New sparse division leaves an empty row at zero.
                winners[row] = sparseDivision ? 0 : -1;
                maxima[row] = sparseDivision ? 0.0 : Double.NaN;
                continue;
            }
            int best = start;
            double maximum = proportion(counts.counts()[start], totals[row], sparseDivision, singlePrecision);
            for (int i = start + 1; i < end; i++) {
                double value = proportion(counts.counts()[i], totals[row], sparseDivision, singlePrecision);
                if (value > maximum) {
                    maximum = value;
                    best = i;
                }
            }
            winners[row] = counts.sampleIndices()[best];
            maxima[row] = maximum;
        }
        return new Result(counts, totals, winners, maxima, sparseDivision, singlePrecision);
    }

    private static double proportion(long count, long total, boolean sparseDivision, boolean singlePrecision) {
        if (singlePrecision) {
            float votes = count, denominator = total;
            return sparseDivision ? votes * (1.0f / denominator) : votes / denominator;
        }
        return sparseDivision ? count * (1.0 / total) : (double) count / total;
    }
}
