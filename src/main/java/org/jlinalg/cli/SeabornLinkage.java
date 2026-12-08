/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import java.util.Comparator;
import java.util.Set;
import java.util.stream.IntStream;

/** Hierarchical linkage and leaf ordering for the SciPy backend selected by seaborn. */
final class SeabornLinkage {
    record Merge(int left, int right, double height, int size) {}
    record Tree(int[] order, Merge[] merges) {
        static Tree identity(int n) {
            return new Tree(IntStream.range(0, n).toArray(), new Merge[0]);
        }
    }
    private record Edge(int a, int b, double height) {}
    static final Set<String> METHODS = Set.of("average", "complete", "weighted", "ward", "single");
    static final Set<String> METRICS = Set.of("euclidean", "cityblock", "cosine", "correlation");

    private SeabornLinkage() {}

    static Tree cluster(double[][] data, boolean rows, String method, String metric) {
        int n = rows ? data.length : data[0].length;
        String axis = rows ? "row" : "col";
        if (n < 2) throw new IllegalArgumentException("Clustering needs at least two observations on the " +
                axis + " axis. Use --" + axis + "-cluster false.");
        long pairs = (long) n * (n - 1) / 2;
        if (pairs > Integer.MAX_VALUE - 8 || pairs * Double.BYTES > Runtime.getRuntime().maxMemory() / 3)
            throw new IllegalArgumentException("The " + axis + " axis needs " + pairs +
                    " distances. Increase Java heap, reduce this axis, or use --" + axis + "-cluster false.");
        // The row accessor avoids storing a second copy of the matrix for column clustering.
        double[] distances = new double[(int) pairs];
        int index = 0;
        for (int i = 0; i < n; i++) for (int j = i + 1; j < n; j++) {
            double d = distance(data, rows, i, j, metric);
            if (!Double.isFinite(d)) throw new IllegalArgumentException("Undefined " + metric + " " + axis
                    + " distance between input positions " + i + " and " + j
                    + ". Resolve missing or constant profiles, change the metric, or disable this axis.");
            distances[index++] = d;
        }
        Edge[] edges = method.equals("single") ? single(n, distances) : chain(n, distances, method);
        Arrays.sort(edges, Comparator.comparingDouble(Edge::height)); // Stable height sort, including ties.
        int[] parent = IntStream.range(0, 2 * n - 1).toArray();
        int[] sizes = new int[parent.length];
        Arrays.fill(sizes, 1);
        Merge[] result = new Merge[n - 1];
        for (int i = 0; i < edges.length; i++) {
            Edge edge = edges[i];
            int x = root(parent, edge.a()), y = root(parent, edge.b()), node = n + i;
            sizes[node] = sizes[x] + sizes[y];
            result[i] = new Merge(Math.min(x, y), Math.max(x, y), edge.height(), sizes[node]);
            parent[x] = node;
            parent[y] = node;
        }
        int[] order = new int[n], stack = new int[n];
        int top = 1, count = 0;
        stack[0] = 2 * n - 2;
        while (top > 0) {
            int item = stack[--top];
            if (item < n) order[count++] = item;
            else {
                Merge merge = result[item - n];
                stack[top++] = merge.right();
                stack[top++] = merge.left();
            }
        }
        return new Tree(order, result);
    }

    private static double distance(double[][] data, boolean rows, int i, int j, String metric) {
        int p = rows ? data[0].length : data.length;
        double m1 = 0, m2 = 0, dot = 0, norm1 = 0, norm2 = 0;
        if (metric.equals("correlation")) {
            for (int k = 0; k < p; k++) {
                m1 += rows ? data[i][k] : data[k][i];
                m2 += rows ? data[j][k] : data[k][j];
            }
            m1 /= p;
            m2 /= p;
        }
        for (int k = 0; k < p; k++) {
            double a = (rows ? data[i][k] : data[k][i]) - m1;
            double b = (rows ? data[j][k] : data[k][j]) - m2;
            switch (metric) {
                case "euclidean" -> dot += (a - b) * (a - b);
                case "cityblock" -> dot += Math.abs(a - b);
                default -> { dot += a * b; norm1 += a * a; norm2 += b * b; }
            }
        }
        return switch (metric) {
            case "euclidean" -> Math.sqrt(dot);
            case "cityblock" -> dot;
            default -> 1 - Math.max(-1, Math.min(1, dot / (Math.sqrt(norm1) * Math.sqrt(norm2))));
        };
    }

    private static int index(int n, int i, int j) {
        int low = Math.min(i, j), high = Math.max(i, j);
        return (int) ((long) low * (2L * n - low - 1) / 2 + high - low - 1);
    }

    private static int root(int[] parent, int x) {
        while (x != parent[x]) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    }

    private static Edge[] single(int n, double[] distances) {
        boolean[] used = new boolean[n];
        double[] nearest = new double[n];
        Arrays.fill(nearest, Double.POSITIVE_INFINITY);
        Edge[] edges = new Edge[n - 1];
        int last = 0;
        for (int k = 0; k < edges.length; k++) {
            used[last] = true;
            int next = -1;
            for (int i = 0; i < n; i++) if (!used[i]) {
                nearest[i] = Math.min(nearest[i], distances[index(n, last, i)]);
                if (next < 0 || nearest[i] < nearest[next]) next = i;
            }
            edges[k] = new Edge(last, next, nearest[next]);
            last = next;
        }
        return edges;
    }

    private static Edge[] chain(int n, double[] distances, String method) {
        int[] sizes = new int[n], path = new int[n];
        Arrays.fill(sizes, 1);
        Edge[] edges = new Edge[n - 1];
        int length = 0;
        for (int step = 0; step < edges.length; step++) {
            if (length == 0) {
                int start = 0;
                while (sizes[start] == 0) start++;
                path[length++] = start;
            }
            int x, y;
            double shortest;
            while (true) {
                x = path[length - 1];
                y = length >= 2 ? path[length - 2] : -1;
                shortest = y < 0 ? Double.POSITIVE_INFINITY : distances[index(n, x, y)];
                for (int i = 0; i < n; i++) if (sizes[i] != 0 && i != x) {
                    double candidate = distances[index(n, x, i)];
                    if (candidate < shortest) { y = i; shortest = candidate; }
                }
                if (length >= 2 && y == path[length - 2]) break;
                path[length++] = y;
            }
            length -= 2;
            if (x > y) { int t = x; x = y; y = t; }
            edges[step] = new Edge(x, y, shortest);
            int nx = sizes[x], ny = sizes[y];
            sizes[x] = 0;
            sizes[y] = nx + ny;
            for (int i = 0; i < n; i++) if (i != y && sizes[i] > 0) {
                int iy = index(n, i, y);
                double a = distances[index(n, i, x)], b = distances[iy];
                distances[iy] = switch (method) {
                    case "complete" -> Math.max(a, b);
                    case "weighted" -> (a + b) / 2;
                    case "ward" -> {
                        double t = 1.0 / (nx + ny + sizes[i]);
                        yield Math.sqrt((sizes[i] + nx) * t * a * a + (sizes[i] + ny) * t * b * b
                                - sizes[i] * t * shortest * shortest);
                    }
                    default -> (nx * a + ny * b) / (nx + ny);
                };
                if (!Double.isFinite(distances[iy])) throw new IllegalArgumentException(
                        "Numeric overflow updating linkage. Rescale matrix values before clustering.");
            }
        }
        return edges;
    }
}
