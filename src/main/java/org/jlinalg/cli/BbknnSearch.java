package org.jlinalg.cli;

import java.util.List;
import java.util.Map;
import java.util.TreeMap;

/** Balanced per-batch KD trees for exact BBKNN distance queries. Ties use the input row index. */
final class BbknnSearch {
    enum Metric { EUCLIDEAN, MANHATTAN, CHEBYSHEV }

    record Neighbors(int[][] index, double[][] distance) {}

    private BbknnSearch() {}

    static Neighbors query(double[][] data, List<String> labels, int dimensions, int perBatch, Metric metric) {
        Map<String, Integer> sizes = new TreeMap<>();
        for (String label : labels) sizes.merge(label, 1, Integer::sum);
        int width = Math.multiplyExact(perBatch, sizes.size());
        Math.multiplyExact(width, data.length); // The downstream CSR uses signed 32-bit offsets.
        Map<String, int[]> members = new TreeMap<>();
        for (var batch : sizes.entrySet()) {
            if (batch.getValue() < perBatch) {
                throw new IllegalArgumentException("Batch " + batch.getKey() + " has fewer than " + perBatch + " cells");
            }
            members.put(batch.getKey(), new int[batch.getValue()]);
            batch.setValue(0);
        }
        for (int i = 0; i < labels.size(); i++) {
            String label = labels.get(i);
            int position = sizes.get(label);
            members.get(label)[position] = i;
            sizes.put(label, position + 1);
        }
        int[][] indices = new int[data.length][width];
        double[][] distances = new double[data.length][width];
        var closest = new Heap(perBatch);
        int start = 0;
        for (int[] rows : members.values()) {
            var tree = new Tree(data, rows, dimensions, metric);
            for (int i = 0; i < data.length; i++) {
                closest.size = 0;
                tree.visit(data[i], 0, rows.length, 0, closest);
                for (int j = 0; j < perBatch; j++) {
                    indices[i][start + j] = closest.ids[j];
                    distances[i][start + j] = metric == Metric.EUCLIDEAN ? Math.sqrt(closest.dist[j]) : closest.dist[j];
                }
            }
            start += perBatch;
        }
        int[] idBuffer = new int[width];
        double[] distBuffer = new double[width];
        for (int i = 0; i < data.length; i++) {
            mergeSort(indices[i], distances[i], idBuffer, distBuffer, 0, width);
        }
        return new Neighbors(indices, distances);
    }

    private static boolean before(double d1, int i1, double d2, int i2) {
        return d1 < d2 || (d1 == d2 && i1 < i2);
    }

    private static void mergeSort(int[] ids, double[] dist, int[] itmp, double[] dtmp, int lo, int hi) {
        if (hi - lo < 2) return;
        int mid = lo + (hi - lo) / 2;
        mergeSort(ids, dist, itmp, dtmp, lo, mid);
        mergeSort(ids, dist, itmp, dtmp, mid, hi);
        int a = lo, b = mid;
        for (int i = lo; i < hi; i++) {
            int from;
            if (b == hi || (a < mid && before(dist[a], ids[a], dist[b], ids[b]))) from = a++;
            else from = b++;
            itmp[i] = ids[from];
            dtmp[i] = dist[from];
        }
        System.arraycopy(itmp, lo, ids, lo, hi - lo);
        System.arraycopy(dtmp, lo, dist, lo, hi - lo);
    }

    private static final class Heap {
        final int[] ids;
        final double[] dist;
        int size;

        Heap(int capacity) {
            ids = new int[capacity];
            dist = new double[capacity];
        }

        void offer(int id, double cost) {
            if (!Double.isFinite(cost)) throw new IllegalArgumentException("Nonfinite distance between input cells");
            if (size < ids.length) {
                int i = size++;
                while (i > 0) {
                    int parent = (i - 1) / 2;
                    if (!before(dist[parent], ids[parent], cost, id)) break;
                    ids[i] = ids[parent];
                    dist[i] = dist[parent];
                    i = parent;
                }
                ids[i] = id;
                dist[i] = cost;
            } else if (before(cost, id, dist[0], ids[0])) {
                int i = 0;
                while (i < size / 2) {
                    int child = i * 2 + 1;
                    if (child + 1 < size && before(dist[child], ids[child], dist[child + 1], ids[child + 1])) child++;
                    if (!before(cost, id, dist[child], ids[child])) break;
                    ids[i] = ids[child];
                    dist[i] = dist[child];
                    i = child;
                }
                ids[i] = id;
                dist[i] = cost;
            }
        }
    }

    private static final class Tree {
        private static final int LEAF = 16;
        final double[][] data;
        final int[] rows;
        final int dimensions;
        final Metric metric;

        Tree(double[][] data, int[] rows, int dimensions, Metric metric) {
            this.data = data;
            this.rows = rows;
            this.dimensions = dimensions;
            this.metric = metric;
            partition(0, rows.length, 0);
        }

        private void partition(int lo, int hi, int depth) {
            if (hi - lo <= LEAF) return;
            int axis = depth % dimensions;
            int mid = lo + (hi - lo) / 2;
            int left = lo, right = hi - 1;
            while (left < right) {
                int pivot = rows[left + (right - left) / 2];
                int i = left, j = right;
                while (i <= j) {
                    while (before(data[rows[i]][axis], rows[i], data[pivot][axis], pivot)) i++;
                    while (before(data[pivot][axis], pivot, data[rows[j]][axis], rows[j])) j--;
                    if (i <= j) {
                        int swap = rows[i];
                        rows[i++] = rows[j];
                        rows[j--] = swap;
                    }
                }
                if (mid <= j) right = j;
                else if (mid >= i) left = i;
                else break;
            }
            partition(lo, mid, depth + 1);
            partition(mid + 1, hi, depth + 1);
        }

        void visit(double[] query, int lo, int hi, int depth, Heap heap) {
            if (hi - lo <= LEAF) {
                for (int i = lo; i < hi; i++) score(query, rows[i], heap);
                return;
            }
            int mid = lo + (hi - lo) / 2;
            int pivot = rows[mid];
            int axis = depth % dimensions;
            double delta = query[axis] - data[pivot][axis];
            boolean leftFirst = delta <= 0;
            visit(query, leftFirst ? lo : mid + 1, leftFirst ? mid : hi, depth + 1, heap);
            score(query, pivot, heap);
            double bound = metric == Metric.EUCLIDEAN ? delta * delta : Math.abs(delta);
            if (heap.size < heap.ids.length || bound <= heap.dist[0]) {
                visit(query, leftFirst ? mid + 1 : lo, leftFirst ? hi : mid, depth + 1, heap);
            }
        }

        private void score(double[] query, int id, Heap heap) {
            double value = 0;
            for (int d = 0; d < dimensions; d++) {
                double delta = query[d] - data[id][d];
                value = switch (metric) {
                    case EUCLIDEAN -> value + delta * delta;
                    case MANHATTAN -> value + Math.abs(delta);
                    case CHEBYSHEV -> Math.max(value, Math.abs(delta));
                };
            }
            heap.offer(id, value);
        }
    }
}
