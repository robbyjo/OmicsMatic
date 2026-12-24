/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.embedding;

import java.util.Arrays;

/**
 * Exact small-data UMAP graph with the smooth distance and fuzzy set conventions of
 * umap-learn 0.5.3. Input coordinates, neighbour distances and memberships use
 * float32 precision. Distance sums use doubles. Self occupies the first slot and
 * other ties are broken by ascending row index.
 *
 * <p>The search visits each unordered pair once. It stores k-1 entries per row,
 * without materializing another pairwise matrix. Cosine distance two disconnects
 * a pair. An insufficient number of eligible neighbours is an explicit error.
 */
public final class UmapFuzzy {
    private UmapFuzzy() {}

    /** Symmetric CSR with sorted columns, plus per-row bandwidths and offsets. */
    public record Graph(int[] offsets, int[] columns, double[] weights, double[] sigmas, double[] rhos) {}

    private static final int MAX_ARRAY = Integer.MAX_VALUE - 8;
    private static final double TOLERANCE = 1e-5;

    /**
     * @param data one nonempty feature vector per observation, or a symmetric nonnegative
     *             distance matrix with a zero diagonal for the precomputed metric
     * @param neighbors effective neighbour count, including self, from 2 to the row count
     * @param metric euclidean, cosine or precomputed
     * @param localConnectivity nonnegative interpolated rank of the first full-strength edge
     * @param mix fuzzy union fraction, from 0 (intersection) to 1 (union)
     */
    public static Graph build(double[][] data, int neighbors, String metric,
                              double localConnectivity, double mix) {
        if (data == null || data.length < 2 || data[0] == null || data[0].length == 0)
            throw new IllegalArgumentException("Supply at least two rows and one feature");
        int n = data.length;
        if (neighbors < 2 || neighbors > n)
            throw new IllegalArgumentException("The neighbour count includes self and must be in [2, rows]");
        checkParameters(localConnectivity, mix);
        boolean cosine = "cosine".equals(metric);
        boolean precomputed = "precomputed".equals(metric);
        if (!precomputed && !cosine && !"euclidean".equals(metric))
            throw new IllegalArgumentException("Choose euclidean, cosine or precomputed distance");
        int width = neighbors - 1;
        if (n >= MAX_ARRAY || (long)n * width > MAX_ARRAY)
            throw new IllegalArgumentException("Too many neighbours to index. Reduce --neighbors or supply a sparse graph");

        long[] edges = precomputed ? fromDistances(data, width) : fromFeatures(data, cosine, width);
        return calibrate(edges, n, width, localConnectivity, mix, false);
    }

    private static void checkParameters(double localConnectivity, double mix) {
        if (!Double.isFinite(localConnectivity) || localConnectivity < 0)
            throw new IllegalArgumentException("Local connectivity must be nonnegative and finite");
        if (!Double.isFinite(mix) || mix < 0 || mix > 1)
            throw new IllegalArgumentException("Fuzzy union fraction must be in [0, 1]");
    }

    private static Graph calibrate(long[] edges, int n, int width, double localConnectivity, double mix,
                                   boolean newton) {
        int neighbors = width + 1;
        double sum = 0;
        for (long edge : edges) sum += distance(edge);
        float globalMean = (float)(sum / ((double)n * neighbors));
        double target = Math.log(neighbors) / Math.log(2);
        double[] sigmas = new double[n], rhos = new double[n];
        for (int row = 0; row < n; row++) {
            int start = row * width, end = start + width;
            Arrays.sort(edges, start, end);
            float rho = offset(edges, start, end, localConnectivity);
            float sigma = smooth(edges, start, end, rho, target, globalMean, 0, newton);
            sigmas[row] = sigma;
            rhos[row] = rho;
            // Reuse the heap as directed CSR, now keyed by column and carrying strength.
            for (int i = start; i < end; i++) {
                float excess = distance(edges[i]) - rho;
                float strength = excess <= 0 || sigma == 0 ? 1 : (float)Math.exp(-excess / sigma);
                edges[i] = (edges[i] << 32) | Float.floatToRawIntBits(strength);
            }
            Arrays.sort(edges, start, end);
        }
        return symmetric(edges, width, sigmas, rhos, mix);
    }

    /** Graph and count of uwot rows which used the best bandwidth after 64 iterations. */
    public record RankedGraph(Graph graph, int bandwidthFallbacks) {}

    /**
     * Build a fuzzy graph from directed, ranked distances between distinct observations.
     * Each row supplies the same k nonself neighbors, nearest first, with zero-based indices.
     * "umap-learn" adds an implicit self slot. "uwot" follows the list(idx, dist)
     * convention of uwot 0.2.5 on the unmodified k columns supplied by Seurat.
     */
    public static RankedGraph fromNeighbors(int[][] indices, double[][] distances, String mode,
                                             double localConnectivity, double mix) {
        checkParameters(localConnectivity, mix);
        return ranked(indices, distances, mode, localConnectivity, mix, false, false);
    }

    /**
     * Scanpy supplies ordered nonself distances, with one implicit self slot.
     * Use safeguarded Newton with umap-learn 0.6.1 and bisection with 0.5.x.
     * For Scanpy k=2 a single nonself entry is sufficient.
     */
    public static Graph scanpy(int[][] indices, double[][] distances, boolean newton) {
        return ranked(indices, distances, "umap-learn", 1, 1, true, newton).graph();
    }

    private static RankedGraph ranked(int[][] indices, double[][] distances, String mode,
                                      double localConnectivity, double mix, boolean scanpy, boolean newton) {
        boolean uwot = "uwot".equals(mode);
        if (!uwot && !"umap-learn".equals(mode))
            throw new IllegalArgumentException("Choose --knn-mode uwot or umap-learn");
        if (indices == null || distances == null || indices.length != distances.length
                || indices.length < 3 || indices[0] == null)
            throw new IllegalArgumentException("Supply matching neighbor indices and distances for at least three rows");
        int n = indices.length, k = indices[0].length;
        if (k < (scanpy ? 1 : 2) || k >= n || (long)n * k > MAX_ARRAY || n >= MAX_ARRAY)
            throw new IllegalArgumentException("Require " + (scanpy ? 1 : 2) + " <= nonself neighbor count < rows and an indexable table");
        int[] seen = new int[n];
        long[] edges = new long[n*k];
        double sum = 0;
        for (int i = 0; i < n; i++) {
            if (indices[i] == null || indices[i].length != k || distances[i] == null || distances[i].length != k)
                throw new IllegalArgumentException("Ragged neighbor table at row " + (i+1));
            for (int j = 0; j < k; j++) {
                int to = indices[i][j];
                if (to < 0 || to >= n || to == i || seen[to] == i+1)
                    throw new IllegalArgumentException("Expected distinct nonself neighbors at row " + (i+1));
                seen[to] = i+1;
                double d = distances[i][j];
                if (d < 0 || !Float.isFinite((float)d) || (j > 0 && d < distances[i][j-1]))
                    throw new IllegalArgumentException("Use nonnegative finite float32 distances in rank order at row " + (i+1));
                if (uwot) sum += d;
                else edges[i*k+j] = ((long)Float.floatToRawIntBits(d == 0 ? 0 : (float)d) << 32) | to;
            }
        }
        if (!uwot) return new RankedGraph(calibrate(edges,n,k,localConnectivity,mix,newton),0);

        // uwot list input keeps rank one for rho and membership, omitting it only
        // from the bandwidth search. Distances and the search use doubles.
        double globalMean = sum / edges.length;
        double target = Math.log(k) / Math.log(2);
        double[] sigmas = new double[n], rhos = new double[n];
        int fallbacks = 0;
        for (int i = 0; i < n; i++) {
            double[] row = distances[i];
            double rho = uwotOffset(row,localConnectivity);
            double lower = 0, upper = Double.POSITIVE_INFINITY, sigma = 1;
            double best = sigma, error = Double.POSITIVE_INFINITY;
            boolean converged = false;
            for (int step = 0; step < 64; step++) {
                double mass = 0;
                for (int j = 1; j < k; j++)
                    mass += row[j] <= rho ? 1 : Math.exp((rho-row[j])/sigma);
                double residual = Math.abs(mass-target);
                if (residual < TOLERANCE) {
                    converged = true;
                    break;
                }
                if (residual < error) {
                    error = residual;
                    best = sigma;
                }
                if (mass > target) upper = sigma;
                else lower = sigma;
                sigma = Double.isInfinite(upper) ? 2*sigma : (upper+lower)/2;
            }
            if (!converged) {
                sigma = best;
                fallbacks++;
            }
            double mean = rho > 0 ? Arrays.stream(row).sum()/k : globalMean;
            sigmas[i] = sigma = Math.max(sigma, 0.001*mean);
            rhos[i] = rho;
            for (int j = 0; j < k; j++) {
                float weight = row[j] <= rho ? 1 : (float)Math.exp((rho-row[j])/sigma);
                edges[i*k+j] = ((long)indices[i][j] << 32) | Float.floatToRawIntBits(weight);
            }
            Arrays.sort(edges, i*k, (i+1)*k);
        }
        return new RankedGraph(symmetric(edges,k,sigmas,rhos,mix),fallbacks);
    }

    private static double uwotOffset(double[] row, double rank) {
        int first = 0;
        while (first < row.length && row[first] == 0) first++;
        if (first == row.length || rank == 0) return 0;
        if (rank >= row.length-first) return row[row.length-1];
        int whole = (int)rank;
        if (whole == 0) return rank*row[first];
        double base = row[first+whole-1];
        return rank-whole < TOLERANCE ? base : base+(rank-whole)*(row[first+whole]-base);
    }

    private static long[] fromDistances(double[][] data, int width) {
        int n = data.length;
        long[] heap = new long[n * width];
        Arrays.fill(heap, Long.MAX_VALUE);
        for (int i = 0; i < n; i++) {
            if (data[i] == null || data[i].length != n)
                throw new IllegalArgumentException("Precomputed distances must be square. Check row " + (i+1));
            if (data[i][i] != 0)
                throw new IllegalArgumentException("Expected zero diagonal distance at row " + (i+1));
            for (int j = 0; j < i; j++) {
                // Validate both triangles before rounding or pruning any pair.
                double x = data[i][j];
                if (x < 0 || !Float.isFinite((float)x) || x != data[j][i])
                    throw new IllegalArgumentException("Expected symmetric, nonnegative finite float32 distances at rows "
                            + (j+1) + " and " + (i+1));
                // Normalize signed zero for numeric ordering of the packed keys.
                float distance = x == 0 ? 0 : (float)x;
                long key = (long)Float.floatToRawIntBits(distance) << 32;
                offer(heap, i * width, width, key | j);
                offer(heap, j * width, width, key | i);
            }
        }
        return heap;
    }

    private static long[] fromFeatures(double[][] data, boolean cosine, int width) {
        int n = data.length, dimensions = data[0].length;
        float[][] points = new float[n][];
        double[] squaredNorm = cosine ? new double[n] : null;
        for (int i = 0; i < n; i++) {
            if (data[i] == null || data[i].length != dimensions)
                throw new IllegalArgumentException("Ragged feature matrix at row " + (i + 1));
            points[i] = new float[dimensions];
            for (int j = 0; j < dimensions; j++) {
                float x = (float)data[i][j];
                if (!Float.isFinite(x))
                    throw new IllegalArgumentException("Nonfinite float32 coordinate at row " + (i+1) + ", column " + (j+1));
                points[i][j] = x;
                if (cosine) squaredNorm[i] += (double)x * x;
            }
        }

        return nearest(points, squaredNorm, width);
    }

    private static long[] nearest(float[][] points, double[] squaredNorm, int width) {
        int n = points.length;
        long[] heap = new long[n * width];
        Arrays.fill(heap, Long.MAX_VALUE);
        for (int i = 0; i < n; i++) {
            float[] a = points[i];
            for (int j = i+1; j < n; j++) {
                float[] b = points[j];
                double sum = 0;
                float d;
                if (squaredNorm == null) {
                    for (int c = 0; c < a.length; c++) {
                        double delta = (double)a[c] - b[c];
                        sum += delta * delta;
                    }
                    d = (float)Math.sqrt(sum);
                    if (!Float.isFinite(d))
                        throw new IllegalArgumentException("Euclidean distance exceeds float32 range. Rescale the features");
                } else {
                    for (int c = 0; c < a.length; c++) sum += (double)a[c] * b[c];
                    double norm = Math.sqrt(squaredNorm[i] * squaredNorm[j]);
                    d = norm == 0 ? 1 : (float)Math.max(0, 1 - sum / norm);
                    if (d >= 2) continue;
                }
                // Nonnegative finite float bits sort numerically. The low word orders ties.
                long key = (long)Float.floatToRawIntBits(d) << 32;
                offer(heap, i * width, width, key | j);
                offer(heap, j * width, width, key | i);
            }
            if (heap[i * width] == Long.MAX_VALUE)
                throw new IllegalArgumentException("Cosine disconnection leaves too few neighbours at row "
                        + (i+1) + ". Reduce --neighbors or supply a precomputed graph");
        }
        return heap;
    }

    static void offer(long[] heap, int base, int size, long item) {
        if (item >= heap[base]) return;
        int at = 0;
        while (at < size / 2) {
            int child = 2 * at + 1;
            if (child+1 < size && heap[base+child] < heap[base+child+1]) child++;
            if (heap[base+child] <= item) break;
            heap[base+at] = heap[base+child];
            at = child;
        }
        heap[base+at] = item;
    }

    static float distance(long key) {
        return Float.intBitsToFloat((int)(key >>> 32));
    }

    static float offset(long[] edges, int first, int end, double rank) {
        while (first < end && distance(edges[first]) == 0) first++;
        if (first == end || rank == 0) return 0;
        if (rank >= end-first) return distance(edges[end-1]);
        int lower = (int)rank;
        if (lower == 0) return (float)(rank * distance(edges[first]));
        float base = distance(edges[first + lower - 1]);
        double fraction = rank - lower;
        return fraction <= TOLERANCE ? base : (float)(base + fraction * (distance(edges[first+lower]) - base));
    }

    // The first distance is omitted from the search but contributes to the scale floor.
    // It is zero for training, and may be nonzero in a query neighborhood.
    static float smooth(long[] edges, int start, int end, float rho, double target,
                        float globalMean, float firstDistance) {
        return smooth(edges, start, end, rho, target, globalMean, firstDistance, false);
    }

    private static float smooth(long[] edges, int start, int end, float rho, double target,
                                float globalMean, float firstDistance, boolean newton) {
        float left = 0, right = Float.POSITIVE_INFINITY, sigma = 1;
        for (int step = 0; step < 64; step++) {
            float mass = 0;
            double slope = 0;
            for (int i = start; i < end; i++) {
                float delta = distance(edges[i]) - rho;
                float weight = delta <= 0 ? 1 : (float)Math.exp(-delta / sigma);
                mass += weight;
                if (newton && delta > 0) slope += delta * weight;
            }
            if (Math.abs(mass - target) < TOLERANCE) break;
            if (mass > target) right = sigma;
            else left = sigma;
            // Newton in inverse bandwidth. Fall back to the bracket if the step escapes it.
            if (newton && slope > 0) {
                double beta = 1.0 / sigma + (mass - target) / slope;
                double candidate = 1.0 / beta;
                if (left < candidate && candidate < right) {
                    sigma = (float)candidate;
                    continue;
                }
            }
            sigma = Float.isInfinite(right) ? 2 * sigma : (left + right) / 2;
        }
        double mean = globalMean;
        if (rho > 0) {
            double sum = firstDistance;
            for (int i = start; i < end; i++) sum += distance(edges[i]);
            mean = sum / (end - start + 1);
        }
        return Math.max(sigma, (float)(0.001 * mean));
    }

    private static Graph symmetric(long[] edges, int width, double[] sigmas, double[] rhos, double mix) {
        int n = sigmas.length;
        // A transpose of positions suffices: position / width recovers the source row.
        int[] incoming = new int[n+1], positions = new int[edges.length];
        for (long edge : edges) incoming[(int)(edge >>> 32) + 1]++;
        for (int i = 1; i <= n; i++) incoming[i] += incoming[i-1];
        int[] offsets = Arrays.copyOf(incoming, n+1);
        for (int i = 0; i < edges.length; i++) positions[offsets[(int)(edges[i] >>> 32)]++] = i;
        offsets[0] = 0;
        for (int row = 0; row < n; row++) {
            int count = merge(row, width, edges, incoming, positions, mix, null, null, 0);
            if (count > MAX_ARRAY - offsets[row])
                throw new IllegalArgumentException("Symmetric graph exceeds CSR capacity. Reduce --neighbors");
            offsets[row+1] = offsets[row] + count;
        }
        int[] columns = new int[offsets[n]];
        double[] weights = new double[columns.length];
        for (int row = 0; row < n; row++)
            merge(row, width, edges, incoming, positions, mix, columns, weights, offsets[row]);
        return new Graph(offsets, columns, weights, sigmas, rhos);
    }

    private static int merge(int row, int width, long[] edges, int[] incoming, int[] positions,
                             double mix, int[] columns, double[] weights, int write) {
        int from = row * width, end = from + width, to = incoming[row], stop = incoming[row+1];
        while (from < end || to < stop) {
            int a = from == end ? Integer.MAX_VALUE : (int)(edges[from] >>> 32);
            int b = to == stop ? Integer.MAX_VALUE : positions[to] / width;
            int col = Math.min(a,b);
            float f = a == col ? Float.intBitsToFloat((int)edges[from++]) : 0;
            float g = b == col ? Float.intBitsToFloat((int)edges[positions[to++]]) : 0;
            float both = f*g;
            float value = (float)mix * (f+g-both) + (float)(1-mix) * both;
            if (value <= 0) continue;
            if (columns != null) {
                columns[write] = col;
                weights[write] = Math.min(1f,value); // A float32 union can round a single ulp above one.
            }
            write++;
        }
        return write;
    }
}
