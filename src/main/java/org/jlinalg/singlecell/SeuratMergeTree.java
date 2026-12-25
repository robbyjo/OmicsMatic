/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

/**
 * Seurat 5.6.0 CountAnchors, BuildSampleTree and pairwise reference selection.
 * Negative entries identify one-based input datasets. Positive entries refer
 * to one-based earlier merge rows.
 */
public final class SeuratMergeTree {
    private SeuratMergeTree() {}

    private static int inputs(int[] sizes) {
        if (sizes == null || sizes.length < 2)
            throw new IllegalArgumentException("Supply cell counts for at least two input datasets");
        for (int i = 0; i < sizes.length; i++)
            if (sizes[i] <= 0)
                throw new IllegalArgumentException("Supply a positive cell count for dataset " + (i+1));
        return sizes.length;
    }

    /**
     * Return stats::hclust's complete-linkage merge matrix before size-based rotation.
     * Each off-diagonal count is the number of anchors in one direction for the pair.
     */
    public static int[][] infer(int[] sizes, int[][] counts) {
        int n = inputs(sizes);
        if (counts == null || counts.length != n)
            throw new IllegalArgumentException("Supply one anchor-count row per dataset");
        double[][] distances = new double[n][];
        int[] node = new int[n];
        for (int i = 0; i < n; i++) {
            if (counts[i] == null || counts[i].length != n || counts[i][i] != 0)
                throw new IllegalArgumentException("Use a square anchor-count matrix with a zero diagonal");
            node[i] = -(i+1);
            distances[i] = new double[i];
            for (int j = 0; j < i; j++) {
                if (counts[i][j] != counts[j][i] || counts[i][j] < 0)
                    throw new IllegalArgumentException("Use symmetric nonnegative anchor counts");
                if (counts[i][j] == 0)
                    throw new IllegalArgumentException("No anchors between datasets " + (j+1) + " and " + (i+1)
                            + ". Check pairwise anchors or supply an explicit merge tree");
                // Seurat counts both directions, then takes the reciprocal of the similarity.
                double similarity = 2.0 * counts[i][j] / Math.min(sizes[i], sizes[j]);
                distances[i][j] = 1.0 / similarity;
            }
        }

        int[] nearest = new int[n];
        for (int i = 0; i < n; i++) nearest[i] = nearestRight(i, node, distances);
        int[][] tree = new int[n-1][2];
        for (int row = 0; row < tree.length; row++) {
            // Keep the earliest active slot on a tie, as in R's hclust.
            int left = -1;
            double best = Double.POSITIVE_INFINITY;
            for (int i = 0; i < n; i++) {
                int j = nearest[i];
                if (node[i] != 0 && j >= 0 && distances[j][i] < best) {
                    best = distances[j][i];
                    left = i;
                }
            }
            int right = nearest[left];
            int a = node[left], b = node[right];
            // Singletons precede groups. Two groups follow merge creation order.
            boolean swap = a > 0 && a > b;
            tree[row][0] = swap ? b : a;
            tree[row][1] = swap ? a : b;
            node[left] = row+1;
            node[right] = 0;
            for (int k = 0; k < n; k++) {
                if (node[k] == 0 || k == left) continue;
                int i = Math.max(left,k), j = Math.min(left,k);
                distances[i][j] = Math.max(distances[i][j], distances[Math.max(right,k)][Math.min(right,k)]);
            }
            // A complete-linkage update can only increase distances to the survivor.
            for (int k = 0; k < n; k++)
                if (node[k] != 0 && (k == left || nearest[k] == left || nearest[k] == right))
                    nearest[k] = nearestRight(k, node, distances);
        }
        return tree;
    }

    private static int nearestRight(int i, int[] node, double[][] distances) {
        double best = Double.POSITIVE_INFINITY;
        int neighbor = -1;
        for (int j = i+1; j < node.length; j++)
            if (node[j] != 0 && distances[j][i] < best) {
                best = distances[j][i];
                neighbor = j;
            }
        return neighbor;
    }

    /**
     * Validate the complete tree and return an independent copy. Unless order is
     * preserved, use the larger dataset or merged group as reference (first column).
     * Equal sizes retain the supplied orientation.
     */
    public static int[][] orient(int[] sizes, int[][] tree, boolean preserveOrder) {
        int n = inputs(sizes);
        if (tree == null || tree.length != n-1)
            throw new IllegalArgumentException("Supply exactly " + (n-1) + " merge rows for " + n + " datasets");
        long[] leaves = new long[n], groups = new long[n-1];
        for (int i = 0; i < n; i++) leaves[i] = sizes[i];
        int[][] result = new int[n-1][2];
        for (int row = 0; row < tree.length; row++) {
            if (tree[row] == null || tree[row].length != 2)
                throw new IllegalArgumentException("Supply two entries in merge row " + (row+1));
            int a = tree[row][0], b = tree[row][1];
            long first = consume(a, row, leaves, groups);
            long second = consume(b, row, leaves, groups);
            groups[row] = first + second;
            boolean swap = !preserveOrder && second > first;
            result[row][0] = swap ? b : a;
            result[row][1] = swap ? a : b;
        }
        // Each valid merge consumes two active nodes and creates one. Only the root remains.
        return result;
    }

    private static long consume(int ref, int row, long[] leaves, long[] groups) {
        if (ref == 0 || ref < -leaves.length || ref > row)
            throw new IllegalArgumentException("Invalid entry " + ref + " in merge row " + (row+1)
                    + ". Use a negative dataset index or a positive earlier row index");
        long[] active = ref < 0 ? leaves : groups;
        int index = Math.abs(ref)-1;
        long size = active[index];
        if (size == 0)
            throw new IllegalArgumentException("Entry " + ref + " reused in merge row " + (row+1)
                    + ". Use each dataset and intermediate group once");
        active[index] = 0;
        return size;
    }
}
