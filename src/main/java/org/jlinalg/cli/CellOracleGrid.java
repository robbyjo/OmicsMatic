/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.List;

/** CellOracle 0.12.0 calculate_grid_arrows, raw two-dimensional flows and kernel mass. */
final class CellOracleGrid {
    record Cell(double x, double y, double dx, double dy, double rx, double ry) {}
    record Point(double x, double y, double mass, double dx, double dy, double rx, double ry) {}

    private static final double SQRT_TWO_PI = Math.sqrt(2.0 * Math.PI);

    private CellOracleGrid() {}

    /** Use the full embedding's limits even when only a cluster's cells contribute shifts. */
    static Point[] project(List<Cell> cells, int steps, int neighbors, double smooth,
                           double xmin, double xmax, double ymin, double ymax) {
        if (cells == null || cells.isEmpty() || neighbors < 1 || neighbors > cells.size())
            throw new IllegalArgumentException("Set neighbors between 1 and the number of cells in this subset.");
        if (steps < 2 || (long) steps * steps > Integer.MAX_VALUE - 8)
            throw new IllegalArgumentException("Use at least two grid steps per axis and a representable grid size.");
        if (!Double.isFinite(smooth) || smooth <= 0)
            throw new IllegalArgumentException("Grid smoothing must be finite and positive.");
        Cell[] subset = cells.toArray(Cell[]::new);
        for (int i = 0; i < subset.length; i++) {
            Cell c = subset[i];
            if (c == null || !finite(c.x, c.y, c.dx, c.dy, c.rx, c.ry))
                throw new IllegalArgumentException("Expected finite coordinates and shifts for cell " + (i + 1));
        }
        double[] xs = axis(xmin, xmax, steps);
        double[] ys = axis(ymin, ymax, steps);
        double sigma = smooth * (((xs[1] - xs[0]) + (ys[1] - ys[0])) / 2.0);
        if (!Double.isFinite(sigma) || sigma <= 0)
            throw new IllegalArgumentException("Grid bandwidth must be finite and positive. Check embedding limits.");

        // Keep one extra distance to detect a tie across the neighbor cutoff.
        int[] order = new int[neighbors < subset.length ? neighbors + 1 : neighbors];
        double[] distances = new double[subset.length];
        Point[] grid = new Point[steps * steps];
        int index = 0;
        // NumPy meshgrid's default xy indexing varies x fastest when flattened.
        for (double y : ys) {
            for (double x : xs) {
                nearest(subset, x, y, distances, order);
                if (order.length > neighbors && distances[order[neighbors - 1]] == distances[order[neighbors]])
                    checkTie(subset, distances, order[neighbors], index);
                double mass = 0, dx = 0, dy = 0, rx = 0, ry = 0;
                for (int j = 0; j < neighbors; j++) {
                    int i = order[j];
                    Cell cell = subset[i];
                    // scipy.stats.norm.pdf on radial distance uses a one-dimensional density.
                    double z = distances[i] / sigma;
                    double w = Math.exp(-0.5 * (z * z)) / SQRT_TWO_PI / sigma;
                    mass += w;
                    dx += cell.dx * w;
                    dy += cell.dy * w;
                    rx += cell.rx * w;
                    ry += cell.ry * w;
                }
                double scale = Math.max(1.0, mass);
                if (!finite(x, y, mass, dx, dy, rx, ry))
                    throw new IllegalArgumentException("Nonfinite kernel mass or shift at grid index " + index);
                grid[index++] = new Point(x, y, mass, dx / scale, dy / scale, rx / scale, ry / scale);
            }
        }
        return grid;
    }

    private static boolean finite(double... values) {
        for (double value : values) if (!Double.isFinite(value)) return false;
        return true;
    }

    private static double[] axis(double lo, double hi, int steps) {
        if (!finite(lo, hi) || hi < lo)
            throw new IllegalArgumentException("Supply finite, ordered embedding limits.");
        // The upper expansion in the source uses the already expanded lower limit.
        lo -= 0.025 * (hi - lo);
        hi += 0.025 * (hi - lo);
        double step = (hi - lo) / (steps - 1);
        if (!finite(lo, hi, step)) throw new IllegalArgumentException("Grid extent overflow.");
        double[] values = new double[steps];
        for (int i = 0; i < steps - 1; i++) values[i] = lo + i * step;
        values[steps - 1] = hi;
        return values;
    }

    /** Select the nearest indices with a bounded max heap, then sort them by increasing distance. */
    private static void nearest(Cell[] cells, double x, double y, double[] distances, int[] heap) {
        for (int i = 0; i < cells.length; i++) {
            double a = cells[i].x - x, b = cells[i].y - y;
            double d = Math.sqrt(a * a + b * b);
            if (!Double.isFinite(d))
                throw new IllegalArgumentException("Distance overflow for cell " + (i + 1));
            distances[i] = d;
        }
        for (int i = 0; i < heap.length; i++) heap[i] = i;
        for (int i = heap.length / 2 - 1; i >= 0; i--) sift(heap, i, heap.length, distances);
        for (int i = heap.length; i < cells.length; i++) {
            if (distances[i] < distances[heap[0]]) {
                heap[0] = i;
                sift(heap, 0, heap.length, distances);
            }
        }
        for (int end = heap.length - 1; end > 0; end--) {
            int last = heap[0];
            heap[0] = heap[end];
            heap[end] = last;
            sift(heap, 0, end, distances);
        }
    }

    private static void sift(int[] heap, int root, int size, double[] distances) {
        int parent = heap[root];
        while (root < size / 2) {
            int child = 2 * root + 1;
            if (child + 1 < size && farther(heap[child + 1], heap[child], distances)) child++;
            if (!farther(heap[child], parent, distances)) break;
            heap[root] = heap[child];
            root = child;
        }
        heap[root] = parent;
    }

    private static boolean farther(int i, int j, double[] distances) {
        return distances[i] > distances[j] || (distances[i] == distances[j] && i > j);
    }

    private static void checkTie(Cell[] cells, double[] distances, int pivot, int index) {
        Cell p = cells[pivot];
        // Inspect all cells at this distance, including those outside the retained heap.
        for (int i = 0; i < cells.length; i++) {
            if (distances[i] != distances[pivot]) continue;
            Cell c = cells[i];
            if (p.dx != c.dx || p.dy != c.dy || p.rx != c.rx || p.ry != c.ry)
                throw new IllegalArgumentException("Ambiguous neighbor tie at grid index " + index
                        + ". Equal distances span the cutoff with different shifts. Check the embedding and k.");
        }
    }
}
