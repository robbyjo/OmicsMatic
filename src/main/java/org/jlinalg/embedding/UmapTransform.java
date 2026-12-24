/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.embedding;

import java.util.Arrays;
import org.jlinalg.stats.NumpyRandomState;

/** Project query rows onto a fixed UMAP reference using a directed bipartite graph. */
public final class UmapTransform {
    private UmapTransform() {}

    public record Settings(int trainingEpochs, long seed, UmapLayout.Curve curve,
                           double learningRate, int negativeSampleRate, double repulsion,
                           double localConnectivity) {
        public Settings {
            if (trainingEpochs != 0 && (trainingEpochs < 3 || trainingEpochs > 1_000_000))
                throw new IllegalArgumentException("Supply at least three training epochs or omit --epochs");
            if (!Double.isFinite(localConnectivity) || localConnectivity < 0)
                throw new IllegalArgumentException("Local connectivity must be nonnegative and finite");
            if (seed < 0 || seed > 0xffffffffL || negativeSampleRate < 1 || negativeSampleRate > 10000
                    || !(learningRate / 4 > 0 && repulsion > 0 && Double.isFinite(learningRate + repulsion))
                    || curve == null || !(curve.a() > 0 && curve.b() > 0 && Double.isFinite(curve.a() + curve.b())))
                throw new IllegalArgumentException("Check transform seed, curve, learning rate, repulsion and sample rate");
        }

        public int epochs(int queries) {
            return trainingEpochs == 0 ? (queries <= 10000 ? 100 : 30) : trainingEpochs / 3;
        }
    }

    /** Ranked edge arrays are row-major. An identical input returns the original map without a new graph. */
    public record Result(double[][] initial, double[][] coordinates, int epochs, boolean identity,
                         int[] neighbors, float[] distances, float[] weights, float cutoff,
                         float[] sigma, float[] rho, int retained, int isolated, int prunedRows) {}

    private static void bounds(int n, int q, int k) {
        if (n < 3 || q < 1 || k < 2 || k >= n)
            throw new IllegalArgumentException("Use at least three reference points, one query and 2 <= k < reference count");
        if ((long)q*k > 10_000_000)
            throw new IllegalArgumentException("Reduce queries or k to at most ten million query neighbor slots");
    }

    private static void validate(double[][] data, int width, String kind) {
        if (width == 0) throw new IllegalArgumentException("Empty " + kind);
        for (int i = 0; i < data.length; i++) {
            if (data[i] == null || data[i].length != width)
                throw new IllegalArgumentException("Wrong " + kind + " column count at row " + (i+1));
            for (double x : data[i]) if (!Float.isFinite((float)x))
                throw new IllegalArgumentException("Nonfinite float32 " + kind + " at row " + (i+1));
        }
    }

    private static float[][] fixed(double[][] map) {
        if (map[0] == null || (map[0].length != 2 && map[0].length != 3))
            throw new IllegalArgumentException("Expected two or three reference dimensions");
        int d = map[0].length;
        validate(map,d,"reference embedding");
        float[][] ref = new float[map.length][d];
        for (int i = 0; i < ref.length; i++) for (int j = 0; j < d; j++) ref[i][j] = (float)map[i][j];
        return ref;
    }

    private static double[][] copy(float[][] a) {
        double[][] result = new double[a.length][a[0].length];
        for (int i = 0; i < a.length; i++)
            for (int j = 0; j < a[i].length; j++) result[i][j] = a[i][j];
        return result;
    }

    private static boolean same(double[][] a, double[][] b) {
        if (a.length != b.length) return false;
        for (int i = 0; i < a.length; i++) for (int j = 0; j < a[i].length; j++)
            if (Float.floatToIntBits((float)a[i][j]) != Float.floatToIntBits((float)b[i][j])) return false;
        return true;
    }

    /** Dense exact search, with rectangular cross-distances for precomputed inputs. */
    public static Result project(double[][] reference, double[][] map, double[][] queries,
                                 int k, String metric, Settings settings) {
        int n = reference.length, q = queries.length;
        bounds(n,q,k);
        boolean distances = "precomputed".equals(metric), cosine = "cosine".equals(metric);
        if (!distances && !cosine && !"euclidean".equals(metric))
            throw new IllegalArgumentException("Choose euclidean, cosine or precomputed");
        if (map.length != n || reference[0] == null)
            throw new IllegalArgumentException("Match the reference matrix and embedding rows");
        int features = reference[0].length;
        if (distances && (features != n || (long)n*n > 16_000_000 || (long)q*n > 16_000_000))
            throw new IllegalArgumentException("Supply a square reference and rectangular query distances up to 16 million cells each");
        if (!distances && (features < 1 || (long)n*q > 200_000_000L/features))
            throw new IllegalArgumentException("Exact projection exceeds 200 million comparisons or lacks features. Supply --query-knn");
        validate(reference,features,"reference matrix");
        validate(queries,features,"query matrix");
        if (distances) {
            for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++)
                if (reference[i][j] < 0 || reference[i][j] != reference[j][i] || i == j && reference[i][j] != 0)
                    throw new IllegalArgumentException("Expected symmetric nonnegative reference distances with zero diagonal");
        }
        var ref = fixed(map);
        if (same(reference,queries))
            return new Result(copy(ref),copy(ref),0,true,new int[0],new float[0],new float[0],0,
                    new float[0],new float[0],0,0,0);
        long[] edges = new long[q*k];
        Arrays.fill(edges, Long.MAX_VALUE);
        for (int i = 0; i < q; i++) {
            for (int j = 0; j < n; j++) {
                double value = distances ? queries[i][j] : distance(queries[i],reference[j],cosine);
                UmapFuzzy.offer(edges,i*k,k,key(value,j));
            }
            Arrays.sort(edges,i*k,(i+1)*k);
        }
        return transform(ref,edges,k,cosine,settings);
    }

    private static double distance(double[] x, double[] y, boolean cosine) {
        double sum = 0, xx = 0, yy = 0;
        for (int i = 0; i < x.length; i++) {
            float a = (float)x[i], b = (float)y[i];
            if (cosine) {
                xx += a*a;
                yy += b*b;
                sum += a*b;
            } else {
                float delta = a-b;
                sum += delta*delta;
            }
        }
        if (!cosine) return Math.sqrt(sum);
        if (xx == 0 || yy == 0) return xx == yy ? 0 : 1;
        return Math.max(0, 1 - sum / Math.sqrt(xx*yy));
    }

    private static long key(double distance, int index) {
        if (distance < 0 || !Float.isFinite((float)distance))
            throw new IllegalArgumentException("Distances must be nonnegative and finite in float32. Check the representation");
        return ((long)Float.floatToIntBits((float)distance + 0f) << 32) | index;
    }

    /** Indices refer to the fixed map. A query has no implicit self slot. */
    public static Result ranked(double[][] map, int[][] indices, double[][] distances, Settings settings) {
        if (indices.length == 0 || indices.length != distances.length || indices[0] == null)
            throw new IllegalArgumentException("Supply a nonempty ranked query table");
        int k = indices[0].length;
        bounds(map.length,indices.length,k);
        long[] edges = new long[indices.length*k];
        int[] seen = new int[map.length];
        for (int i = 0; i < indices.length; i++) {
            if (indices[i] == null || distances[i] == null || indices[i].length != k || distances[i].length != k)
                throw new IllegalArgumentException("Match query neighbor counts at row " + (i+1));
            for (int j = 0; j < k; j++) {
                int col = indices[i][j];
                if (col < 0 || col >= map.length || seen[col] == i+1 || j > 0 && distances[i][j] < distances[i][j-1])
                    throw new IllegalArgumentException("Use distinct reference neighbors in distance order at query " + (i+1));
                seen[col] = i+1;
                edges[i*k+j] = key(distances[i][j],col);
            }
        }
        return transform(fixed(map),edges,k,false,settings);
    }

    private static Result transform(float[][] ref, long[] edges, int k, boolean cosine, Settings settings) {
        int q = edges.length / k, d = ref[0].length, epochs = settings.epochs(q);
        int[] indices = new int[edges.length];
        float[] distances = new float[edges.length], weights = new float[edges.length];
        float[] sigma = new float[q], rho = new float[q];
        float[][] points = new float[q][d];
        double mean = 0;
        for (int p = 0; p < edges.length; p++) {
            indices[p] = (int)edges[p];
            mean += distances[p] = UmapFuzzy.distance(edges[p]);
        }
        mean /= edges.length;
        double target = Math.log(k)/Math.log(2);
        float max = 0;
        int isolated = 0;
        long[] ordered = new long[k];
        for (int i = 0; i < q; i++) {
            int first = i*k, end = first+k;
            rho[i] = UmapFuzzy.offset(edges,first,end,Math.max(0,settings.localConnectivity-1));
            sigma[i] = UmapFuzzy.smooth(edges,first+1,end,rho[i],target,(float)mean,distances[first]);
            for (int p = first; p < end; p++) {
                float delta = distances[p]-rho[i];
                weights[p] = cosine && distances[p] >= 2 ? 0 : delta <= 0 || sigma[i] == 0
                        ? 1 : (float)Math.exp(-delta / sigma[i]);
                max = Math.max(max,weights[p]);
                ordered[p-first] = ((long)indices[p] << 32) | p;
            }
            // Initialization uses CSR column order before pruning. The optimizer uses distance order.
            Arrays.sort(ordered);
            float total = 0;
            for (long index : ordered) total += weights[(int)index];
            if (total == 0) {
                Arrays.fill(points[i],Float.NaN);
                isolated++;
                continue;
            }
            for (long index : ordered) {
                int p = (int)index;
                if (weights[p] == 1) {
                    System.arraycopy(ref[indices[p]],0,points[i],0,d);
                    break;
                }
                for (int j = 0; j < d; j++) points[i][j] += weights[p]/total * ref[indices[p]][j];
            }
        }
        double[][] initial = copy(points);
        float cutoff = max / epochs;
        int[] row = new int[q+1];
        int pruned = 0;
        for (int i = 0; i < q; i++) {
            row[i+1] = row[i];
            for (int p = i*k; p < (i+1)*k; p++) if (weights[p] > 0 && weights[p] >= cutoff) row[i+1]++;
            if (row[i+1] == row[i] && !Float.isNaN(points[i][0])) pruned++;
        }
        int[] col = new int[row[q]];
        double[] w = new double[row[q]];
        for (int p = 0, j = 0; p < edges.length; p++) if (weights[p] > 0 && weights[p] >= cutoff) {
            col[j] = indices[p];
            w[j++] = weights[p];
        }
        var options = new UmapLayout.Options(d,Math.max(2,epochs),settings.seed,"supplied",settings.curve,
                settings.learningRate/4,settings.negativeSampleRate,settings.repulsion);
        if (max > 0 && epochs > 1)
            UmapLayout.optimize(row,col,w,max,points,ref,options,epochs,new NumpyRandomState(settings.seed));
        for (int i = 0; i < q; i++) for (int j = 0; j < d; j++)
            if (!Double.isNaN(initial[i][0]) && (!Double.isFinite(initial[i][j]) || !Float.isFinite(points[i][j])))
                throw new IllegalArgumentException("Projection overflow. Check map coordinates and learning rate");
        return new Result(initial,copy(points),epochs,false,indices,distances,weights,cutoff,
                sigma,rho,row[q],isolated,pruned);
    }
}
