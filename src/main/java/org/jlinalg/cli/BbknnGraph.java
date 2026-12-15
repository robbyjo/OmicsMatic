package org.jlinalg.cli;

import java.util.Arrays;
import java.util.List;

/** Exact per-batch neighbours, UMAP fuzzy connectivities and BBKNN reciprocal trimming. */
final class BbknnGraph {
    record Sparse(int[] indptr, int[] indices, double[] data) {}
    record Result(int[][] neighborIndices, double[][] neighborDistances, Sparse distances,
                  Sparse connectivities, int reportedNeighbors, int effectiveTrim) {}

    private BbknnGraph() {}

    static Result compute(String edition, double[][] embedding, List<String> batches, int neighborsWithinBatch,
                          int nPcs, Integer trim, String metric, double setOpMixRatio, double localConnectivity) {
        if (!"1.4.1".equals(edition) && !"1.5.1".equals(edition)) {
            throw new IllegalArgumentException("Supported BBKNN editions are 1.4.1 and 1.5.1");
        }
        if (embedding == null || batches == null || embedding.length == 0 || embedding.length != batches.size()
                || embedding[0] == null || embedding[0].length == 0) {
            throw new IllegalArgumentException("Supply a nonempty cell-by-component matrix and one batch per cell");
        }
        if (neighborsWithinBatch < 1 || nPcs < 1 || !Double.isFinite(setOpMixRatio)
                || setOpMixRatio < 0 || setOpMixRatio > 1 || !Double.isFinite(localConnectivity) || localConnectivity < 0) {
            throw new IllegalArgumentException("Invalid neighbour count, component count, UMAP set mix or local connectivity");
        }
        int dimensions = Math.min(nPcs, embedding[0].length);
        for (int i = 0; i < embedding.length; i++) {
            if (batches.get(i) == null || embedding[i] == null || embedding[i].length != embedding[0].length) {
                throw new IllegalArgumentException("Missing batch or ragged embedding at cell " + (i + 1));
            }
            for (int j = 0; j < dimensions; j++) {
                if (!Double.isFinite(embedding[i][j])) throw new IllegalArgumentException("Nonfinite embedding coordinate");
            }
        }
        BbknnSearch.Metric calculation = switch (metric) {
            case "euclidean", "l2", "minkowski", "p" -> BbknnSearch.Metric.EUCLIDEAN;
            case "manhattan", "cityblock", "l1" -> BbknnSearch.Metric.MANHATTAN;
            case "chebyshev", "infinity" -> BbknnSearch.Metric.CHEBYSHEV;
            default -> throw new IllegalArgumentException("Unsupported exact metric: " + metric);
        };
        var neighbors = BbknnSearch.query(embedding, batches, dimensions, neighborsWithinBatch, calculation);
        int[][] indices = neighbors.index();
        double[][] ranks = neighbors.distance();
        int width = ranks[0].length;
        int effectiveTrim = trim == null ? Math.multiplyExact(10, width) : trim;
        double sum = 0;
        for (double[] row : ranks) {
            for (double value : row) {
                float distance = (float)value;
                if (!Float.isFinite(distance)) throw new IllegalArgumentException("Distance exceeds UMAP float32 range");
                sum += distance;
            }
        }
        float globalMean = (float)(sum / ((double)ranks.length * width));
        float[] rho = new float[ranks.length];
        float[] sigma = new float[ranks.length];
        for (int i = 0; i < ranks.length; i++) {
            rho[i] = offset(ranks[i], localConnectivity);
            sigma[i] = bandwidth(ranks[i], rho[i], globalMean);
        }
        Sparse distanceGraph = directed(indices, ranks, null, null);
        Sparse memberships = directed(indices, ranks, rho, sigma);
        Sparse graph = combine(memberships, setOpMixRatio);
        if (effectiveTrim > 0) graph = trim(graph, effectiveTrim);
        return new Result(indices, ranks, distanceGraph, graph, distanceGraph.indptr[1] + 1, effectiveTrim);
    }

    private static float offset(double[] row, double localConnectivity) {
        int first = 0;
        while (first < row.length && (float)row[first] == 0) first++;
        int positive = row.length - first;
        if (positive == 0 || localConnectivity == 0) return 0;
        if (positive < localConnectivity) return (float)row[row.length - 1];
        int whole = (int)Math.floor(localConnectivity);
        float fraction = (float)(localConnectivity - whole);
        if (whole == 0) return fraction * (float)row[first];
        float base = (float)row[first + whole - 1];
        if (fraction > 1e-5f) base += fraction * ((float)row[first + whole] - base);
        return base;
    }

    private static float bandwidth(double[] row, float rho, float globalMean) {
        double target = Math.log(row.length) / Math.log(2);
        float low = 0, high = Float.POSITIVE_INFINITY, mid = 1;
        for (int iteration = 0; iteration < 64; iteration++) {
            float mass = 0;
            // UMAP deliberately begins with the second distance here.
            for (int j = 1; j < row.length; j++) {
                float delta = (float)row[j] - rho;
                mass += delta > 0 ? (float)Math.exp(-delta / mid) : 1.0f;
            }
            if (Math.abs(mass - target) < 1e-5) break;
            if (mass > target) {
                high = mid;
                mid = (low + high) / 2;
            } else {
                low = mid;
                mid = high == Float.POSITIVE_INFINITY ? 2 * mid : (low + high) / 2;
            }
        }
        double mean = globalMean;
        if (rho > 0) {
            double sum = 0;
            for (double distance : row) sum += (float)distance;
            mean = sum / row.length;
        }
        return Math.max(mid, (float)(0.001 * mean));
    }

    private static double weight(boolean membership, double distance, float rho, float sigma) {
        if (!membership) return distance;
        float residual = (float)distance - rho;
        return residual <= 0 || sigma == 0 ? 1 : (float)Math.exp(-residual / sigma);
    }

    private static Sparse directed(int[][] ids, double[][] distances, float[] rho, float[] sigma) {
        boolean membership = rho != null;
        int n = ids.length;
        int[] offsets = new int[n + 1];
        for (int i = 0; i < n; i++) {
            int count = 0;
            for (int j = 0; j < ids[i].length; j++) {
                if (ids[i][j] != i && weight(membership, distances[i][j], membership ? rho[i] : 0,
                        membership ? sigma[i] : 0) != 0) count++;
            }
            offsets[i + 1] = Math.addExact(offsets[i], count);
        }
        int[] columns = new int[offsets[n]];
        double[] values = new double[columns.length];
        long[] order = new long[ids[0].length];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < order.length; j++) order[j] = (long)ids[i][j] << 32 | (j & 0xffffffffL);
            Arrays.sort(order);
            int write = offsets[i];
            for (long pair : order) {
                int column = (int)(pair >>> 32);
                if (column == i) continue;
                double value = weight(membership, distances[i][(int)pair], membership ? rho[i] : 0, membership ? sigma[i] : 0);
                if (value != 0) {
                    columns[write] = column;
                    values[write++] = value;
                }
            }
        }
        return new Sparse(offsets, columns, values);
    }

    private static Sparse transpose(Sparse graph) {
        int n = graph.indptr.length - 1;
        int[] offsets = new int[n + 1];
        for (int column : graph.indices) offsets[column + 1]++;
        for (int i = 0; i < n; i++) offsets[i + 1] += offsets[i];
        int[] next = Arrays.copyOf(offsets, n);
        int[] columns = new int[graph.indices.length];
        double[] values = new double[columns.length];
        for (int i = 0; i < n; i++) {
            for (int j = graph.indptr[i]; j < graph.indptr[i + 1]; j++) {
                int write = next[graph.indices[j]]++;
                columns[write] = i;
                values[write] = graph.data[j];
            }
        }
        return new Sparse(offsets, columns, values);
    }

    private static Sparse combine(Sparse directed, double mix) {
        Sparse reverse = transpose(directed);
        int n = directed.indptr.length - 1;
        int[] offsets = new int[n + 1];
        for (int i = 0; i < n; i++) offsets[i + 1] = Math.addExact(offsets[i],
                combineRow(directed, reverse, i, (float)mix, null, null, 0));
        int[] columns = new int[offsets[n]];
        double[] values = new double[columns.length];
        for (int i = 0; i < n; i++) combineRow(directed, reverse, i, (float)mix, columns, values, offsets[i]);
        return new Sparse(offsets, columns, values);
    }

    private static int combineRow(Sparse forward, Sparse reverse, int row, float mix,
                                  int[] columns, double[] values, int start) {
        int a = forward.indptr[row], endA = forward.indptr[row + 1];
        int b = reverse.indptr[row], endB = reverse.indptr[row + 1];
        int size = 0;
        while (a < endA || b < endB) {
            int ca = a == endA ? Integer.MAX_VALUE : forward.indices[a];
            int cb = b == endB ? Integer.MAX_VALUE : reverse.indices[b];
            int col = Math.min(ca, cb);
            float x = col == ca ? (float)forward.data[a++] : 0;
            float y = col == cb ? (float)reverse.data[b++] : 0;
            float intersection = x * y;
            float value = mix * (x + y - intersection) + (1 - mix) * intersection;
            if (value != 0) {
                if (columns != null) {
                    columns[start + size] = col;
                    values[start + size] = value;
                }
                size++;
            }
        }
        return size;
    }

    private static Sparse trim(Sparse graph, int limit) {
        int n = graph.indptr.length - 1;
        double[] threshold = new double[n];
        boolean needsTrim = false;
        for (int i = 0; i < n; i++) {
            int from = graph.indptr[i], to = graph.indptr[i + 1];
            if (to - from <= limit) continue;
            double[] row = Arrays.copyOfRange(graph.data, from, to);
            Arrays.sort(row);
            threshold[i] = row[row.length - limit];
            needsTrim = true;
        }
        if (!needsTrim) return graph;
        int[] offsets = new int[n + 1];
        int write = 0;
        // Both original endpoint thresholds are applied to the symmetric graph. Ties remain.
        for (int i = 0; i < n; i++) {
            for (int p = graph.indptr[i]; p < graph.indptr[i + 1]; p++) {
                int col = graph.indices[p];
                double value = graph.data[p];
                if (value >= threshold[i] && value >= threshold[col]) {
                    graph.indices[write] = col;
                    graph.data[write++] = value;
                }
            }
            offsets[i + 1] = write;
        }
        return new Sparse(offsets, Arrays.copyOf(graph.indices, write), Arrays.copyOf(graph.data, write));
    }
}
