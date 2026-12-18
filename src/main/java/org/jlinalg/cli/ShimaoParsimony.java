/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;

/**
 * Equal-weight unordered parsimony for the human mitochondrial character matrix.
 * Input row order determines insertion order and resolves ties. The returned tree
 * is unrooted. A tied resolution does not imply additional evidence for a split.
 */
final class ShimaoParsimony {
    /** Leaves are numbered by row, followed by trivalent internal vertices. */
    record Result(int[][] neighbors, int score, int[] steps, int initialScore,
                  int improvements, boolean exhaustive) { }

    private static final int UNKNOWN = 31; // Any of the five observed states.
    private static final int EXACT_LIMIT = 8;
    private final int n;
    private final int[] fixed, sites;
    private final int fixedCost;
    private int[][] tree;
    // Directed Fitch sets, indexed by vertex and slot of the excluded neighbor.
    private final byte[][][] sets;
    private final int[][] stamp;
    private int revision;

    private int[][] bestTree;
    private int bestScore;

    /** Calls use 0 through 4 for distinct states and -1 for an unknown observation. */
    static Result fit(int[][] calls) {
        if (calls == null || calls.length < 3 || calls.length > 256)
            throw new IllegalArgumentException("Supply 3 to 256 human samples.");
        if (calls[0] == null || calls[0].length < 1 || calls[0].length > 16_569)
            throw new IllegalArgumentException("Supply 1 to 16569 mitochondrial characters.");
        for (int[] row : calls) {
            if (row == null || row.length != calls[0].length)
                throw new IllegalArgumentException("Provide the same characters for every sample.");
            for (int x : row) if (x < -1 || x > 4)
                throw new IllegalArgumentException("Use character states 0 to 4 or -1 for missing.");
        }
        return new ShimaoParsimony(calls).solve();
    }

    private ShimaoParsimony(int[][] calls) {
        n = calls.length;
        fixed = new int[calls[0].length];
        int[] informative = new int[fixed.length];
        int k = 0;
        for (int j = 0; j < fixed.length; j++) {
            int seen = 0, repeated = 0;
            for (int[] row : calls) if (row[j] >= 0) {
                int bit = 1 << row[j];
                repeated |= bit & seen;
                seen |= bit;
            }
            // If at most one state repeats, every singleton can be put on a
            // terminal edge. All topologies attain the distinct-state bound.
            if (Integer.bitCount(repeated) < 2) fixed[j] = Math.max(0, Integer.bitCount(seen) - 1);
            else informative[k++] = j;
        }
        fixedCost = Arrays.stream(fixed).sum();
        sites = Arrays.copyOf(informative, k);
        int vertices = 2 * n - 2;
        tree = new int[vertices][];
        sets = new byte[vertices][][];
        stamp = new int[vertices][];
        for (int u = 0; u < vertices; u++) {
            int degree = u < n ? 1 : 3;
            tree[u] = new int[degree];
            sets[u] = new byte[degree][k];
            stamp[u] = new int[degree];
            if (u < n) for (int i = 0; i < k; i++) {
                int x = calls[u][sites[i]];
                sets[u][0][i] = (byte) (x == -1 ? UNKNOWN : 1 << x);
            }
        }
    }

    private Result solve() {
        star();
        for (int leaf = 3; leaf < n; leaf++) insertBest(leaf);
        int initial = score(null);
        int improvements = 0;
        bestScore = initial;
        if (n <= EXACT_LIMIT && n > 3) {
            saveTree();
            star();
            enumerate(3);
            tree = bestTree;
            revision++;
        } else if (n > EXACT_LIMIT) {
            int delta;
            while ((delta = improve()) < 0) {
                bestScore += delta;
                improvements++;
            }
        }
        int[] steps = fixed.clone();
        int cost = score(steps);
        if (bestScore != cost || Arrays.stream(steps).sum() != cost)
            throw new IllegalStateException("Tree length and character costs disagree.");
        return new Result(tree, cost, steps, initial, improvements, n <= EXACT_LIMIT);
    }

    private void star() {
        for (int i = 0; i < 3; i++) {
            tree[i][0] = n;
            tree[n][i] = i;
        }
        revision++;
    }

    private int slot(int u, int v) {
        for (int i = 0; i < tree[u].length; i++) if (tree[u][i] == v) return i;
        throw new IllegalStateException("Missing reciprocal edge.");
    }

    /** The component reached from u through slot i. No root choice is stored. */
    private byte[] from(int u, int i) {
        int v = tree[u][i];
        if (v < n) return sets[v][0];
        int back = slot(v, u);
        byte[] result = sets[v][back];
        if (stamp[v][back] != revision) {
            byte[] a = from(v, (back + 1) % 3), b = from(v, (back + 2) % 3);
            for (int j = 0; j < result.length; j++) result[j] = (byte) combine(a[j], b[j]);
            stamp[v][back] = revision;
        }
        return result;
    }

    private static int combine(int a, int b) {
        int intersection = a & b;
        return intersection != 0 ? intersection : a | b;
    }

    private int cost(byte[] a, byte[] b, int[] steps) {
        int changes = 0;
        for (int j = 0; j < sites.length; j++) if ((a[j] & b[j]) == 0) {
            if (steps != null) steps[sites[j]]++;
            changes++;
        }
        return changes;
    }

    private int score(int[] steps) {
        // For scoring alone, bisect the pendant edge at the first sample.
        return fixedCost + cost(sets[0][0], from(0, 0), steps) + subtree(tree[0][0], 0, steps);
    }

    private int subtree(int u, int parent, int[] steps) {
        if (u < n) return 0;
        int back = slot(u, parent);
        int i = (back + 1) % 3, j = (back + 2) % 3;
        return cost(from(u, i), from(u, j), steps)
                + subtree(tree[u][i], u, steps) + subtree(tree[u][j], u, steps);
    }

    private void insert(int u, int i, int leaf) {
        int v = tree[u][i], middle = n + leaf - 2;
        tree[v][slot(v, u)] = middle;
        tree[u][i] = middle;
        tree[middle][0] = u;
        tree[middle][1] = v;
        tree[middle][2] = leaf;
        tree[leaf][0] = middle;
        revision++;
    }

    private void undo(int u, int i) {
        int middle = tree[u][i], v = tree[middle][1];
        tree[v][slot(v, middle)] = u;
        tree[u][i] = v;
        revision++;
    }

    private void insertBest(int leaf) {
        byte[] sample = sets[leaf][0];
        int best = Integer.MAX_VALUE, vertex = -1, edge = -1;
        for (int u = n; u < n + leaf - 2; u++) {
            for (int i = 0; i < 3; i++) {
                int v = tree[u][i];
                if (v > u) continue;
                byte[] a = from(u, i), b = from(v, slot(v, u));
                int extra = 0;
                // Bisecting the old edge gives a set of optimal states at
                // the midpoint. Only disjoint new observations add a step.
                for (int j = 0; j < sites.length; j++) {
                    if ((combine(a[j], b[j]) & sample[j]) == 0) extra++;
                }
                if (extra < best) {
                    best = extra;
                    vertex = u;
                    edge = i;
                }
            }
        }
        insert(vertex, edge, leaf);
    }

    private void saveTree() {
        bestTree = new int[tree.length][];
        for (int i = 0; i < tree.length; i++) bestTree[i] = tree[i].clone();
    }

    // Deleting the last leaf and suppressing its degree-two neighbor gives
    // exactly one predecessor. For the final leaf all edges can be compared
    // directly, so only the best extension of each predecessor needs scoring.
    private void enumerate(int leaf) {
        if (leaf == n - 1) {
            insertBest(leaf);
            int candidate = score(null);
            if (candidate < bestScore) {
                bestScore = candidate;
                saveTree();
            }
            int middle = n + leaf - 2, u = tree[middle][0];
            undo(u, slot(u, middle));
            return;
        }
        for (int u = n; u < n + leaf - 2; u++) {
            for (int i = 0; i < 3; i++) if (tree[u][i] < u) {
                insert(u, i, leaf);
                enumerate(leaf + 1);
                undo(u, i);
            }
        }
    }

    private static int quartet(int a, int b, int c, int d) {
        return ((a & b) == 0 ? 1 : 0) + ((c & d) == 0 ? 1 : 0)
                + ((combine(a, b) & combine(c, d)) == 0 ? 1 : 0);
    }

    /** Compare both nearest-neighbor interchanges at each internal edge. */
    private int improve() {
        int best = 0, left = -1, right = -1, li = -1, ri = -1;
        for (int u = n; u < tree.length; u++) {
            for (int i = 0; i < 3; i++) {
                int v = tree[u][i];
                if (v < n || v > u) continue;
                int j = slot(v, u);
                byte[] a = from(u, (i + 1) % 3), b = from(u, (i + 2) % 3);
                byte[] c = from(v, (j + 1) % 3), d = from(v, (j + 2) % 3);
                // All four detached subtrees keep their existing internal costs.
                int bc = 0, bd = 0;
                for (int t = 0; t < sites.length; t++) {
                    int current = quartet(a[t], b[t], c[t], d[t]);
                    bc += quartet(a[t], c[t], b[t], d[t]) - current;
                    bd += quartet(a[t], d[t], c[t], b[t]) - current;
                }
                if (Math.min(bc, bd) < best) {
                    best = Math.min(bc, bd);
                    left = u;
                    right = v;
                    li = (i + 2) % 3;
                    ri = (j + (bc <= bd ? 1 : 2)) % 3;
                }
            }
        }
        if (best < 0) {
            int x = tree[left][li], y = tree[right][ri];
            tree[left][li] = y;
            tree[right][ri] = x;
            tree[x][slot(x, left)] = right;
            tree[y][slot(y, right)] = left;
            revision++;
        }
        return best;
    }
}
