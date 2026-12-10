/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;

/**
 * Java implementation of the sliding-midpoint partitions and simple box shrinking
 * used by RANN's ANN 1.1.3. ANN copyright 1997–2010 University of Maryland,
 * Sunil Arya and David Mount. The upstream notice and LGPL 2.1 terms accompany
 * the package in org/jlinalg/cli/rann.
 */
final class RannTree {
    private record Box(double[] low, double[] high) {}
    private record Task(Node node, int start, int end, Box box) {}
    private record Face(int axis, double value, boolean lower) {}
    private static final class Node {
        int point = -1;
        int axis;
        double cut, low, high;
        Node left, right;
        Face[] faces;
    }
    private final double[][] points;
    private final int[] permutation;
    private final Node root = new Node();
    private final Box bounds;

    RannTree(double[][] points, boolean bd) {
        this.points = points;
        this.permutation = new int[points.length];
        Arrays.setAll(permutation, i -> i);
        bounds = extent(0, points.length);
        for (int d = 0; d < bounds.low.length; d++) {
            if (!Double.isFinite(bounds.high[d] + bounds.low[d]) || !Double.isFinite(bounds.high[d] - bounds.low[d]))
                throw new IllegalArgumentException("Coordinate range overflows ANN partition arithmetic. Center or rescale the coordinates.");
        }
        ArrayDeque<Task> work = new ArrayDeque<>();
        work.push(new Task(root, 0, points.length, bounds));
        while (!work.isEmpty()) {
            Task t = work.pop();
            Node node = t.node;
            if (t.end - t.start == 1) {
                node.point = permutation[t.start];
                continue;
            }
            Box inner = extent(t.start, t.end);
            if (bd && shrink(t, inner, work)) continue;
            split(t, inner, work);
        }
    }

    private Box extent(int start, int end) {
        double[] low = points[permutation[start]].clone();
        double[] high = low.clone();
        for (int i = start + 1; i < end; i++) {
            double[] point = points[permutation[i]];
            for (int d = 0; d < low.length; d++) {
                low[d] = Math.min(low[d], point[d]);
                high[d] = Math.max(high[d], point[d]);
            }
        }
        return new Box(low, high);
    }

    private static double longest(Box box) {
        double result = 0;
        for (int d = 0; d < box.low.length; d++) result = Math.max(result, box.high[d] - box.low[d]);
        return result;
    }

    private static boolean shrink(Task t, Box tight, ArrayDeque<Task> work) {
        double gap = longest(tight) * 0.5;
        if (gap == 0) {
            throw new IllegalArgumentException("The BD shrink rule cannot separate coincident/subnormal coordinates. Use --treetype kd.");
        }
        List<Face> faces = new ArrayList<>();
        double[] low = t.box.low.clone(), high = t.box.high.clone();
        for (int d = 0; d < low.length; d++) {
            if (tight.low[d] - low[d] >= gap) {
                low[d] = tight.low[d];
                faces.add(new Face(d, low[d], true));
            }
            if (high[d] - tight.high[d] >= gap) {
                high[d] = tight.high[d];
                faces.add(new Face(d, high[d], false));
            }
        }
        if (faces.size() < 2) return false;
        // Simple shrinking encloses every point. The outer child is empty.
        t.node.faces = faces.toArray(Face[]::new);
        t.node.left = new Node();
        work.push(new Task(t.node.left, t.start, t.end, new Box(low, high)));
        return true;
    }

    private void split(Task t, Box tight, ArrayDeque<Task> work) {
        int axis = 0;
        double cutoff = 0.999 * longest(t.box);
        double maxSpread = -1;
        for (int d = 0; d < tight.low.length; d++) {
            double spread = tight.high[d] - tight.low[d];
            if (t.box.high[d] - t.box.low[d] >= cutoff && spread > maxSpread) {
                axis = d;
                maxSpread = spread;
            }
        }
        Node node = t.node;
        node.axis = axis;
        node.low = t.box.low[axis];
        node.high = t.box.high[axis];
        double mid = (node.low + node.high) / 2;
        node.cut = Math.max(tight.low[axis], Math.min(tight.high[axis], mid));
        int firstEqual = partition(t.start, t.end, axis, node.cut, false);
        int afterEqual = partition(firstEqual, t.end, axis, node.cut, true);
        int pivot = Math.min(afterEqual, Math.max(firstEqual, t.start + (t.end-t.start)/2));
        if (mid < tight.low[axis]) pivot = t.start + 1;
        if (mid > tight.high[axis]) pivot = t.end - 1;
        double[] upper = t.box.high.clone(), lower = t.box.low.clone();
        upper[axis] = lower[axis] = node.cut;
        node.left = new Node();
        node.right = new Node();
        work.push(new Task(node.right, pivot, t.end, new Box(lower, t.box.high)));
        work.push(new Task(node.left, t.start, pivot, new Box(t.box.low, upper)));
    }

    private int partition(int start, int end, int axis, double cut, boolean includeEqual) {
        int front = start, back = end - 1;
        while (front <= back) {
            double value = points[permutation[front]][axis];
            if (value < cut || (includeEqual && value == cut)) {
                front++;
                continue;
            }
            value = points[permutation[back]][axis];
            if (value > cut || (!includeEqual && value == cut)) {
                back--;
                continue;
            }
            int tmp = permutation[front];
            permutation[front++] = permutation[back];
            permutation[back--] = tmp;
        }
        return front;
    }

    record Neighbors(int[] indices, double[] squaredDistances) {
        Neighbors(int k) {
            this(new int[k], new double[k]);
            Arrays.fill(squaredDistances, Double.MAX_VALUE);
        }
        double worst() { return squaredDistances[squaredDistances.length-1]; }

        void insert(int index, double squared) {
            int n = indices.length;
            // Insert after earlier equal distances, including at the k-neighbor boundary.
            int lo = 0, hi = n;
            while (lo < hi) {
                int middle = lo + (hi-lo)/2;
                if (squaredDistances[middle] <= squared) lo = middle+1;
                else hi = middle;
            }
            if (lo == n) return;
            System.arraycopy(indices, lo, indices, lo+1, n-lo-1);
            System.arraycopy(squaredDistances, lo, squaredDistances, lo+1, n-lo-1);
            indices[lo] = index;
            squaredDistances[lo] = squared;
        }
    }

    private record Pending(Node node, double bound) {}
    enum Search { STANDARD, PRIORITY, RADIUS }

    Neighbors nearest(double[] point, int k, Search search, double eps, double radius) {
        Neighbors result = new Neighbors(k);
        double errorFactor = (1+eps)*(1+eps);
        double radiusBound = radius*radius;
        double initial = 0, maxSquared = 0;
        for (int d = 0; d < point.length; d++) {
            double a = bounds.low[d] - point[d], b = point[d] - bounds.high[d];
            double delta = Math.max(0, Math.max(a,b));
            initial += delta * delta;
            double range = Math.max(Math.abs(a), Math.abs(b));
            maxSquared += range*range;
        }
        if (!Double.isFinite(maxSquared) || maxSquared == Double.MAX_VALUE)
            throw new IllegalArgumentException("Squared Euclidean distance can overflow or meet ANN's missing sentinel. Center or rescale the coordinates.");
        boolean priority = search == Search.PRIORITY;
        if (priority && initial * errorFactor >= result.worst()) return result;
        Deque<Pending> stack = new ArrayDeque<>();
        Queue<Pending> pending = priority ? new PriorityQueue<>(Comparator.comparingDouble(Pending::bound)) : stack;
        Node node = root;
        double bound = initial;
        while (true) {
            while (node != null && node.point < 0) {
                if (node.faces != null) {
                    double inner = faceDistance(node.faces, point);
                    node = node.left;
                    if (priority && inner > bound) {
                        pending.add(new Pending(node, inner));
                        node = null;
                    }
                    bound = inner;
                } else {
                    double delta = point[node.axis] - node.cut;
                    boolean leftFirst = delta < 0;
                    double outside = Math.max(0, leftFirst ? node.low-point[node.axis] : point[node.axis]-node.high);
                    double farBound = bound + (delta*delta - outside*outside);
                    Pending far = new Pending(leftFirst ? node.right : node.left, farBound == 0 ? 0 : farBound);
                    if (priority) pending.add(far);
                    else stack.push(far);
                    node = leftFirst ? node.left : node.right;
                }
            }
            if (node != null) {
                double squared = 0;
                double[] location = points[node.point];
                for (int d = 0; d < point.length; d++) {
                    double delta = point[d]-location[d];
                    squared += delta*delta;
                }
                if (search != Search.RADIUS || squared <= radiusBound) result.insert(node.point+1, squared);
            }
            do {
                Pending next = pending.poll();
                if (next == null) return result;
                bound = next.bound;
                boolean visit = search == Search.RADIUS ? bound*errorFactor <= radiusBound : bound*errorFactor < result.worst();
                if (visit) {
                    node = next.node;
                    break;
                }
                if (priority) return result;
            } while (true);
        }
    }

    private static double faceDistance(Face[] faces, double[] query) {
        double sum = 0;
        for (Face f : faces) {
            double outside = f.lower ? f.value-query[f.axis] : query[f.axis]-f.value;
            if (outside > 0) sum += outside*outside;
        }
        return sum;
    }
}
