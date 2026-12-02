/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.Objects;

/**
 * Categorical transfer scores from already computed sparse anchor weights.
 * This is the one-hot matrix multiplication used by Seurat's TransferData;
 * it does not find anchors, fit a reference, normalize counts or run Azimuth.
 * Class order is supplied explicitly and an anchor class of -1 denotes a
 * missing source label. Missing-label weight is not reassigned or normalized.
 */
public final class ReferenceLabelScores {
    private ReferenceLabelScores() { }

    /**
     * Returns query-by-class scores for canonical compressed-column weights.
     * Rows of the sparse matrix index {@code anchorClasses}; columns index
     * query cells. Weights must be finite and nonnegative. Values and column
     * sums are used as supplied, including zero mass and arithmetic overflow.
     * Class identifiers are 0..classCount-1, with -1 reserved for missing labels.
     */
    public static double[][] scores(int classCount, int[] anchorClasses,
            int[] columnPointers, int[] rowIndices, double[] weights) {
        Objects.requireNonNull(anchorClasses, "anchorClasses");
        Objects.requireNonNull(columnPointers, "columnPointers");
        Objects.requireNonNull(rowIndices, "rowIndices");
        Objects.requireNonNull(weights, "weights");
        if (classCount < 1 || anchorClasses.length == 0
                || columnPointers.length == 0 || rowIndices.length != weights.length
                || columnPointers[0] != 0
                || columnPointers[columnPointers.length - 1] != weights.length)
            throw new IllegalArgumentException("Complete canonical sparse weights and positive class/anchor counts required");
        for (int label : anchorClasses)
            if (label < -1 || label >= classCount)
                throw new IllegalArgumentException("Anchor class is outside the supplied class order");
        for (int column = 0; column + 1 < columnPointers.length; column++) {
            int start = columnPointers[column], end = columnPointers[column + 1];
            if (start < 0 || start > end || end > weights.length)
                throw new IllegalArgumentException("Invalid sparse column pointers");
            int previous = -1;
            for (int entry = start; entry < end; entry++) {
                int row = rowIndices[entry];
                if (row <= previous || row >= anchorClasses.length)
                    throw new IllegalArgumentException("Sparse row indices must be in range and strictly increasing within each column");
                if (!Double.isFinite(weights[entry]) || weights[entry] < 0)
                    throw new IllegalArgumentException("Prepared source weights must be finite and nonnegative");
                previous = row;
            }
        }
        double[][] result = new double[columnPointers.length - 1][classCount];
        for (int column = 0; column < result.length; column++) {
            for (int entry = columnPointers[column]; entry < columnPointers[column + 1]; entry++) {
                int label = anchorClasses[rowIndices[entry]];
                if (label >= 0) result[column][label] += weights[entry];
            }
        }
        return result;
    }

    /** R which.max semantics: first maximum, ignoring missing/NaN; -1 if none. */
    public static int firstMaximum(double[] scores) {
        Objects.requireNonNull(scores, "scores");
        int best = -1;
        for (int index = 0; index < scores.length; index++)
            if (!Double.isNaN(scores[index])
                    && (best < 0 || scores[index] > scores[best])) best = index;
        return best;
    }
}
