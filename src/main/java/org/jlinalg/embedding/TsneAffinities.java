/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.embedding;

import java.util.Arrays;

/** Sparse, symmetrized Gaussian affinities for Euclidean Barnes-Hut t-SNE. */
record TsneAffinities(int[][] columns, double[][] weights, int neighbors) {
    static TsneAffinities from(double[][] data, double perplexity) {
        int n = data.length;
        int k = Math.min(n - 1, (int) (3 * perplexity + 1));
        var tree = new NeighborTree(data);
        int[][] directed = new int[n][];
        double[][] conditionals = new double[n][];
        int[] incomingCounts = new int[n];
        var heap = new Candidates(k);
        float[] squared = new float[k];
        for (int i = 0; i < n; i++) {
            heap.size = 0;
            tree.query(tree.root, i, heap);
            int[] cols = heap.indices.clone();
            Arrays.sort(cols);
            for (int j = 0; j < k; j++) {
                squared[j] = (float) squaredDistance(data[i], data[cols[j]]);
                if (!Float.isFinite(squared[j])) throw new IllegalArgumentException("Distances overflow float32. Rescale the input");
                incomingCounts[cols[j]]++;
            }
            directed[i] = cols;
            conditionals[i] = conditional(squared, Math.log((float) perplexity));
        }

        int[][] sources = new int[n][];
        int[][] offsets = new int[n][];
        for (int i = 0; i < n; i++) {
            sources[i] = new int[incomingCounts[i]];
            offsets[i] = new int[incomingCounts[i]];
        }
        Arrays.fill(incomingCounts, 0);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < k; j++) {
                int to = directed[i][j];
                int at = incomingCounts[to]++;
                sources[to][at] = i;
                offsets[to][at] = j;
            }
        }
        int[][] columns = new int[n][];
        double[][] weights = new double[n][];
        double total = 0;
        for (int i = 0; i < n; i++) {
            int[] incoming = sources[i];
            int[] cols = new int[k + incoming.length];
            double[] values = new double[cols.length];
            int a = 0, b = 0, size = 0;
            while (a < k || b < incoming.length) {
                int out = a < k ? directed[i][a] : n;
                int in = b < incoming.length ? incoming[b] : n;
                int j = Math.min(out, in);
                double weight = 0;
                if (out == j) weight += conditionals[i][a++];
                if (in == j) weight += conditionals[j][offsets[i][b++]];
                if (weight > 0) {
                    cols[size] = j;
                    values[size++] = weight;
                    total += weight;
                }
            }
            columns[i] = Arrays.copyOf(cols, size);
            weights[i] = Arrays.copyOf(values, size);
            sources[i] = null;
            offsets[i] = null;
        }
        if (!(total > 0)) throw new ArithmeticException("No positive t-SNE affinities could be computed");
        for (double[] row : weights) for (int j = 0; j < row.length; j++) row[j] /= total;
        return new TsneAffinities(columns, weights, k);
    }

    private static double[] conditional(float[] squared, double targetEntropy) {
        double[] probabilities = new double[squared.length];
        double beta = 1, lower = 0, upper = Double.POSITIVE_INFINITY;
        for (int step = 0; step < 100; step++) {
            double sum = 0;
            for (int j = 0; j < squared.length; j++) {
                probabilities[j] = Math.exp(-beta * squared[j]);
                sum += probabilities[j];
            }
            if (sum == 0) sum = (float) 1e-8;
            double meanSquared = 0;
            for (int j = 0; j < squared.length; j++) {
                probabilities[j] /= sum;
                meanSquared += squared[j] * probabilities[j];
            }
            double difference = Math.log(sum) + beta * meanSquared - targetEntropy;
            if (Math.abs(difference) <= 1e-5) break;
            if (difference > 0) {
                lower = beta;
                beta = Double.isInfinite(upper) ? 2 * beta : (beta + upper) / 2;
            } else {
                upper = beta;
                beta = (beta + lower) / 2;
            }
        }
        return probabilities;
    }

    private static double squaredDistance(double[] a, double[] b) {
        double sum = 0;
        for (int j = 0; j < a.length; j++) {
            double d = a[j] - b[j];
            sum += d * d;
        }
        return sum;
    }

    // The worst retained (distance, row index) is at the root. This also gives
    // a stable neighbor set when a tie falls exactly on the k-neighbor boundary.
    private static final class Candidates {
        final int[] indices;
        final double[] distances;
        int size;
        Candidates(int k) { indices = new int[k]; distances = new double[k]; }
        boolean full() { return size == indices.length; }
        private boolean worse(int i, int j) {
            return distances[i] > distances[j] || (distances[i] == distances[j] && indices[i] > indices[j]);
        }
        private void swap(int i, int j) {
            int index = indices[i]; indices[i] = indices[j]; indices[j] = index;
            double dist = distances[i]; distances[i] = distances[j]; distances[j] = dist;
        }
        void offer(int index, double distance) {
            if (!full()) {
                int at = size++;
                indices[at] = index;
                distances[at] = distance;
                while (at > 0) {
                    int parent = (at - 1) / 2;
                    if (!worse(at, parent)) break;
                    swap(at, parent);
                    at = parent;
                }
                return;
            }
            if (distance > distances[0] || (distance == distances[0] && index >= indices[0])) return;
            indices[0] = index;
            distances[0] = distance;
            int at = 0;
            while (2 * at + 1 < size) {
                int child = 2 * at + 1;
                if (child + 1 < size && worse(child + 1, child)) child++;
                if (!worse(child, at)) break;
                swap(child, at);
                at = child;
            }
        }
    }

    private record Node(int start, int end, double[] min, double[] max, int axis, double split, Node left, Node right) {}
    private static final class NeighborTree {
        final double[][] data;
        final int[] order;
        final Node root;
        NeighborTree(double[][] data) {
            this.data = data;
            order = new int[data.length];
            for (int i = 0; i < order.length; i++) order[i] = i;
            root = build(0, order.length);
        }
        private Node build(int start, int end) {
            double[] min = data[order[start]].clone(), max = min.clone();
            for (int i = start + 1; i < end; i++) {
                double[] point = data[order[i]];
                for (int d = 0; d < min.length; d++) {
                    min[d] = Math.min(min[d], point[d]);
                    max[d] = Math.max(max[d], point[d]);
                }
            }
            int axis = 0;
            for (int d = 1; d < min.length; d++) if (max[d] - min[d] > max[axis] - min[axis]) axis = d;
            if (end - start <= 32) return new Node(start, end, min, max, axis, 0, null, null);
            int mid = (start + end) >>> 1;
            selectMedian(start, end - 1, mid, axis);
            return new Node(start, end, min, max, axis, data[order[mid]][axis], build(start, mid), build(mid, end));
        }
        private void selectMedian(int low, int high, int middle, int axis) {
            while (low < high) {
                double pivot = data[order[(low + high) >>> 1]][axis];
                int a = low, b = high;
                while (a <= b) {
                    while (data[order[a]][axis] < pivot) a++;
                    while (data[order[b]][axis] > pivot) b--;
                    if (a <= b) {
                        int tmp = order[a]; order[a++] = order[b]; order[b--] = tmp;
                    }
                }
                if (middle <= b) high = b;
                else if (middle >= a) low = a;
                else return;
            }
        }
        void query(Node node, int i, Candidates heap) {
            double[] point = data[i];
            if (heap.full()) {
                double bound = 0;
                for (int d = 0; d < point.length; d++) {
                    double delta = Math.max(0, Math.max(node.min[d] - point[d], point[d] - node.max[d]));
                    bound += delta * delta;
                }
                if (bound > heap.distances[0]) return;
            }
            if (node.left == null) {
                for (int p = node.start; p < node.end; p++) {
                    int j = order[p];
                    if (i != j) heap.offer(j, squaredDistance(point, data[j]));
                }
                return;
            }
            boolean leftFirst = point[node.axis] < node.split;
            query(leftFirst ? node.left : node.right, i, heap);
            query(leftFirst ? node.right : node.left, i, heap);
        }
    }
}
