/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.Arrays;
import java.util.ArrayList;
import java.util.concurrent.CancellationException;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;
import java.util.concurrent.atomic.AtomicInteger;

/** Exact Euclidean search following RANN 2.6.2's sliding-midpoint ANN tree and first-match tie ordering. */
final class RannNeighbors {
    private final double[][] points;
    private final int[] indices;
    private final Node root;

    private record Node(int axis, int point, double cut, double low, double high, Node left, Node right) {}

    RannNeighbors(double[][] points) {
        this.points = points;
        int dimension = points[0].length;
        double[] low = points[0].clone();
        double[] high = low.clone();
        indices = new int[points.length];
        for (int i = 0; i < points.length; i++) {
            if (points[i].length != dimension) throw new IllegalArgumentException("Rows have different feature counts");
            indices[i] = i;
            for (int d = 0; d < dimension; d++) {
                double x = points[i][d];
                if (!Double.isFinite(x)) throw new IllegalArgumentException("Provide finite numeric features for each cell");
                low[d] = Math.min(low[d], x);
                high[d] = Math.max(high[d], x);
            }
        }
        for (int d = 0; d < dimension; d++) {
            if (!Double.isFinite(high[d] - low[d]) || !Double.isFinite(high[d] + low[d])) {
                throw new IllegalArgumentException("Feature coordinates exceed the finite ANN splitting range");
            }
        }
        root = build(0, points.length, low, high);
    }

    // Each leaf contains exactly one input row, including coincident observations.
    private Node build(int start, int end, double[] low, double[] high) {
        int n = end - start;
        if (n == 1) return new Node(-1, indices[start], 0, 0, 0, null, null);
        double longest = 0;
        for (int d = 0; d < low.length; d++) longest = Math.max(longest, high[d] - low[d]);
        int axis = 0;
        double best = -1, min = 0, max = 0;
        for (int d = 0; d < low.length; d++) {
            if (high[d] - low[d] < 0.999 * longest) continue;
            double a = points[indices[start]][d], b = a;
            for (int j = start + 1; j < end; j++) {
                double x = points[indices[j]][d];
                a = Math.min(a, x);
                b = Math.max(b, x);
            }
            if (b - a > best) {
                best = b - a;
                min = a;
                max = b;
                axis = d;
            }
        }
        double lower = low[axis], upper = high[axis];
        double ideal = (lower + upper) / 2;
        double cut = Math.max(min, Math.min(max, ideal));
        int less = partition(start, end, axis, cut, false);
        int equalEnd = partition(less, end, axis, cut, true);
        int boundary = start + Math.max(less - start, Math.min(equalEnd - start, n / 2));
        if (ideal < min) boundary = start + 1;
        if (ideal > max) boundary = end - 1;
        high[axis] = cut;
        Node left = build(start, boundary, low, high);
        high[axis] = upper;
        low[axis] = cut;
        Node right = build(boundary, end, low, high);
        low[axis] = lower;
        return new Node(axis, -1, cut, lower, upper, left, right);
    }

    private int partition(int start, int end, int axis, double cut, boolean withEquals) {
        int i = start, j = end - 1;
        while (true) {
            while (i < end && (withEquals ? points[indices[i]][axis] <= cut : points[indices[i]][axis] < cut)) i++;
            while (j >= start && (withEquals ? points[indices[j]][axis] > cut : points[indices[j]][axis] >= cut)) j--;
            if (i > j) return i;
            int tmp = indices[i];
            indices[i++] = indices[j];
            indices[j--] = tmp;
        }
    }

    int[] neighbors(int k, int threads) {
        int[] result = new int[Math.multiplyExact(points.length, k)];
        if (threads == 1) {
            queryRows(k, result, new AtomicInteger());
            return result;
        }
        var workers = Executors.newFixedThreadPool(threads);
        var tasks = new ArrayList<Future<?>>(threads);
        var next = new AtomicInteger();
        try {
            for (int i = 0; i < threads; i++) tasks.add(workers.submit(() -> queryRows(k, result, next)));
            for (var task : tasks) task.get();
        } catch (InterruptedException ex) {
            Thread.currentThread().interrupt();
            throw new IllegalStateException("Native neighbor search interrupted", ex);
        } catch (ExecutionException ex) {
            if (ex.getCause() instanceof RuntimeException failure) throw failure;
            if (ex.getCause() instanceof Error failure) throw failure;
            throw new IllegalStateException("Native neighbor search failed", ex.getCause());
        } finally {
            workers.shutdownNow();
            boolean interrupted = false;
            while (!workers.isTerminated()) {
                try { workers.awaitTermination(1, TimeUnit.SECONDS); }
                catch (InterruptedException ex) { interrupted = true; }
            }
            if (interrupted) Thread.currentThread().interrupt();
        }
        return result;
    }

    private void queryRows(int k, int[] result, AtomicInteger next) {
        // Workers share the immutable tree. All scratch is private, and each query writes one fixed output row.
        int[] ids = new int[k + 1];
        double[] distances = new double[k + 1];
        final int block = 16;
        for (int start = next.getAndAdd(block); start < points.length; start = next.getAndAdd(block)) {
            int end = Math.min(points.length, start + block);
            for (int i = start; i < end; i++) {
                if (Thread.currentThread().isInterrupted()) throw new CancellationException("Neighbor search interrupted");
                Arrays.fill(ids, -1);
                Arrays.fill(distances, Double.POSITIVE_INFINITY);
                search(root, points[i], 0, ids, distances);
                if (ids[k] < 0) throw new IllegalArgumentException("Euclidean distances overflowed; use finite, rescaled coordinates");
                // Rphenograph removes the first returned position, which can represent another cell at distance zero.
                for (int j = 0; j < k; j++) result[i * k + j] = ids[j + 1] + 1;
            }
        }
    }

    private void search(Node node, double[] query, double bound, int[] ids, double[] distances) {
        int last = ids.length - 1;
        if (node.axis < 0) {
            double squared = 0;
            double[] point = points[node.point];
            for (int d = 0; d < query.length; d++) {
                double delta = query[d] - point[d];
                squared += delta * delta;
                if (squared >= distances[last]) return;
            }
            int j = last;
            while (j > 0 && squared < distances[j - 1]) {
                distances[j] = distances[j - 1];
                ids[j] = ids[j - 1];
                j--;
            }
            distances[j] = squared;
            ids[j] = node.point;
            return;
        }
        double delta = query[node.axis] - node.cut;
        boolean lower = delta < 0;
        search(lower ? node.left : node.right, query, bound, ids, distances);
        double outside = Math.max(0, lower ? node.low - query[node.axis] : query[node.axis] - node.high);
        double farBound = bound + (delta * delta - outside * outside);
        if (farBound < distances[last]) search(lower ? node.right : node.left, query, farBound, ids, distances);
    }
}
