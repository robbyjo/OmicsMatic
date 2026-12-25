/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.Arrays;

/**
 * Ordinary Seurat 5.6.0 TransferData from scored anchors and ranked
 * query-to-anchored-query neighbors. Indices are zero-based throughout.
 * See R/integration.R (FindWeights, TransferData) and src/integration.cpp
 * (FindWeightsC) at satijalab/seurat commit 75dfa8603befe31505e6287d32dc86c607732bd6.
 */
public final class SeuratTransferWeights {
    private SeuratTransferWeights() {}

    public record Anchor(int reference, int query, double score) {}

    /** The query cell on the anchor side of a supplied neighbor pair. */
    public record Neighbor(int query, double distance) {}

    /**
     * Positive weights in canonical compressed-column form, with original anchor
     * rows and target query columns. Scores and optional continuous values are
     * query by class and query by feature respectively. Missing weight is the
     * mass assigned to references lacking a class, before any label prediction.
     */
    public record Result(int[] pointers, int[] rows, double[] weights, double[][] scores,
                         double[] missingWeight, double[][] values) {}

    /**
     * Class codes follow the caller's class order, with -1 for a missing label.
     * Reference values, when supplied, are reference by feature. Each row of
     * neighbors ranks k distinct anchored query cells for one target. The kth
     * distance sets the radius before expansion to at most k anchor rows.
     * Ties retain the supplied rank order. No nearest-neighbor search is done.
     *
     * @throws IllegalArgumentException for invalid inputs or undefined weights
     */
    public static Result transfer(int[] referenceClasses, int classCount, double[][] referenceValues,
                                  Anchor[] anchors, Neighbor[][] neighbors, double sdWeight) {
        if (referenceClasses == null || referenceClasses.length == 0 || classCount < 1)
            throw new IllegalArgumentException("Supply reference class codes and a positive class count");
        for (int i = 0; i < referenceClasses.length; i++) {
            if (referenceClasses[i] < -1 || referenceClasses[i] >= classCount)
                throw new IllegalArgumentException("Invalid class code at reference index " + i);
        }
        int features = checkValues(referenceValues, referenceClasses.length);
        Weights matrix = weights(referenceClasses.length, anchors, neighbors, sdWeight);
        int[] pointers = matrix.pointers, rows = matrix.rows;
        double[] weights = matrix.weights;
        int[] classes = new int[anchors.length];
        for (int r = 0; r < anchors.length; r++) classes[r] = referenceClasses[anchors[r].reference];
        int n = neighbors.length;
        double[] missing = new double[n];
        double[][] values = referenceValues == null ? null : new double[n][features];
        for (int target = 0; target < n; target++) {
            for (int p = pointers[target]; p < pointers[target + 1]; p++) {
                int r = rows[p];
                double w = weights[p];
                if (classes[r] == -1) missing[target] += w;
                if (values != null) {
                    double[] input = referenceValues[anchors[r].reference];
                    for (int j = 0; j < features; j++) values[target][j] += input[j] * w;
                }
            }
            if (values != null) {
                for (double value : values[target]) {
                    if (!Double.isFinite(value)) throw invalid(target, "Continuous transfer overflow");
                }
            }
        }
        double[][] scores = ReferenceLabelScores.scores(classCount, classes, pointers, rows, weights);
        return new Result(pointers, rows, weights, scores, missing, values);
    }

    /** Positive weights, with anchor rows and query columns in compressed-column order. */
    public record Weights(int[] pointers, int[] rows, double[] weights) {}

    /**
     * Construct the sparse FindWeightsC kernel without requiring reference labels.
     * Supply one row of ranked anchored-query neighbors for each target query cell.
     * The last distance sets its radius. Original anchor order breaks expansion ties.
     *
     * @throws IllegalArgumentException for invalid anchors, ranks or undefined weights
     */
    public static Weights weights(int referenceCount, Anchor[] anchors, Neighbor[][] neighbors, double sdWeight) {
        if (referenceCount < 1) throw new IllegalArgumentException("Require a positive reference cell count");
        if (anchors == null || anchors.length == 0 || neighbors == null || neighbors.length == 0)
            throw new IllegalArgumentException("Supply scored anchors and one neighbor list per query");
        if (!(sdWeight > 0 && Double.isFinite(sdWeight)))
            throw new IllegalArgumentException("Require finite positive sd.weight");
        double scale = 2.0 / sdWeight;
        scale *= scale;
        if (!(scale > 0 && Double.isFinite(scale)))
            throw new IllegalArgumentException("The kernel scale (2/sd.weight)^2 exceeds the numeric range");

        int n = neighbors.length;
        int[] first = new int[n], next = new int[anchors.length];
        int distinct = indexAnchors(anchors, referenceCount, first, next);
        if (neighbors[0] == null || neighbors[0].length < 2 || neighbors[0].length > distinct)
            throw invalid(0, "Require 2 <= k.weight <= distinct anchored query cells (" + distinct + ")");
        int k = neighbors[0].length;
        if ((long) n * k > Integer.MAX_VALUE - 8L)
            throw new IllegalArgumentException("The requested sparse weight matrix exceeds array capacity");

        int[] pointers = new int[n + 1], rows = new int[n * k], seen = new int[n];
        double[] weights = new double[rows.length], raw = new double[anchors.length];
        int used = 0;
        for (int target = 0; target < n; target++) {
            Neighbor[] ranked = neighbors[target];
            double radius = checkNeighbors(target, ranked, k, first, seen);
            int start = used, expanded = 0;
            for (Neighbor neighbor : ranked) {
                if (expanded == k) break;
                double similarity = 1.0 - neighbor.distance / radius;
                for (int r = first[neighbor.query]; r >= 0 && expanded < k; r = next[r]) {
                    // FindWeightsC counts even a zero-score or radius-boundary
                    // row against k. Preserve its 1 - exp rounding as well.
                    expanded++;
                    double w = 1.0 - Math.exp(-similarity * anchors[r].score / scale);
                    if (w > 0) {
                        raw[r] = w;
                        rows[used++] = r;
                    }
                }
            }

            // Eigen materializes the sparse column in anchor-row order before
            // normalizing. Sorting earlier could change which anchors survive.
            Arrays.sort(rows, start, used);
            double mass = 0;
            for (int p = start; p < used; p++) mass += raw[rows[p]];
            if (!(mass > 0 && Double.isFinite(mass)))
                throw invalid(target, "Zero or nonfinite weight mass. Check distances, scores and sd.weight");
            for (int p = start; p < used; p++) weights[p] = raw[rows[p]] / mass;
            pointers[target + 1] = used;
        }
        if (used < rows.length) {
            rows = Arrays.copyOf(rows, used);
            weights = Arrays.copyOf(weights, used);
        }
        return new Weights(pointers, rows, weights);
    }

    private static int checkValues(double[][] values, int references) {
        if (values == null) return 0;
        if (values.length != references || values[0] == null || values[0].length == 0)
            throw new IllegalArgumentException("Supply one nonempty value row per reference");
        int width = values[0].length;
        for (int i = 0; i < references; i++) {
            if (values[i] == null || values[i].length != width)
                throw new IllegalArgumentException("Ragged value row at reference index " + i);
            for (double v : values[i]) {
                if (!Double.isFinite(v))
                    throw new IllegalArgumentException("Nonfinite value at reference index " + i);
            }
        }
        return width;
    }

    private static int indexAnchors(Anchor[] anchors, int referenceCount, int[] first, int[] next) {
        Arrays.fill(first, -1);
        int distinct = 0;
        // Prepending backwards preserves the source order for each query cell,
        // including noncontiguous occurrences in the original anchor list.
        for (int r = anchors.length - 1; r >= 0; r--) {
            Anchor a = anchors[r];
            if (a == null || a.reference < 0 || a.reference >= referenceCount
                    || a.query < 0 || a.query >= first.length)
                throw new IllegalArgumentException("Invalid reference or query at anchor index " + r);
            if (!(a.score >= 0 && a.score <= 1))
                throw invalid(a.query, "Require finite scores in [0,1] at anchor index " + r);
            if (first[a.query] == -1) distinct++;
            next[r] = first[a.query];
            first[a.query] = r;
        }
        int[] seen = new int[referenceCount];
        for (int q = 0; q < first.length; q++) {
            for (int r = first[q]; r >= 0; r = next[r]) {
                int ref = anchors[r].reference;
                if (seen[ref] == q + 1) throw invalid(q, "Duplicate anchor pair for reference index " + ref);
                seen[ref] = q + 1;
            }
        }
        return distinct;
    }

    private static double checkNeighbors(int target, Neighbor[] ranked, int k, int[] first, int[] seen) {
        if (ranked == null || ranked.length != k)
            throw invalid(target, "Expected exactly " + k + " ranked neighbors");
        double last = 0;
        for (int j = 0; j < k; j++) {
            Neighbor neighbor = ranked[j];
            if (neighbor == null || neighbor.query < 0 || neighbor.query >= first.length
                    || first[neighbor.query] < 0)
                throw invalid(target, "Expected an anchored query cell at rank " + (j + 1));
            if (seen[neighbor.query] == target + 1)
                throw invalid(target, "Repeated query neighbor at rank " + (j + 1));
            seen[neighbor.query] = target + 1;
            if (!Double.isFinite(neighbor.distance) || neighbor.distance < last)
                throw invalid(target, "Require finite nonnegative distances in rank order at rank " + (j + 1));
            last = neighbor.distance;
        }
        if (last == 0) throw invalid(target, "Zero kth distance. Check duplicate embeddings and k.weight");
        return last;
    }

    private static IllegalArgumentException invalid(int target, String message) {
        return new IllegalArgumentException("Query index " + target + ". " + message);
    }
}
