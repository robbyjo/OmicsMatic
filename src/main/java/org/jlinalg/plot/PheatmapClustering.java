package org.jlinalg.plot;

import java.util.Arrays;
import java.util.Set;

/** Clusters input profiles without subsequently reordering branches by expression. */
final class PheatmapClustering {
    private static final Set<String> METHODS = Set.of("single", "complete", "average", "mcquitty",
            "median", "centroid", "ward", "ward.D", "ward.D2");
    private static final Set<String> METRICS = Set.of("euclidean", "manhattan", "maximum",
            "binary", "canberra", "minkowski", "correlation");
    private final int n;
    private final double[][] dist;
    private final boolean[] active;
    private final int[] nearest;
    private final double[] best;
    private final int[] node;
    private final int[] size;
    private final String method;

    static PheatmapPreparation.Tree cluster(double[][] profiles, String metric, String method) {
        if (!METHODS.contains(method) || !METRICS.contains(metric))
            throw new IllegalArgumentException("Unknown hclust method or distance: " + method + ", " + metric);
        return new PheatmapClustering(profiles, metric, method).agglomerate();
    }

    private PheatmapClustering(double[][] x, String metric, String method) {
        n = x.length;
        if (n < 2 || n > 65536) throw new IllegalArgumentException("Clustering requires 2 to 65,536 profiles per axis");
        this.method = method;
        dist = new double[n][];
        active = new boolean[n];
        nearest = new int[n];
        best = new double[n];
        node = new int[n];
        size = new int[n];
        Arrays.fill(active, true);
        Arrays.fill(size, 1);
        for (int i = 0; i < n; i++) {
            node[i] = -(i + 1);
            dist[i] = new double[n - i - 1];
            for (int j = i + 1; j < n; j++) {
                double d = distance(x[i], x[j], metric);
                if (method.equals("ward.D2")) d *= d;
                if (!Double.isFinite(d)) throw new IllegalArgumentException(
                        "Undefined " + metric + " distance between input profiles " + (i+1) + " and " + (j+1)
                        + "; check missing measurements and constant profiles");
                dist[i][j-i-1] = d;
            }
            refresh(i);
        }
    }

    private static double distance(double[] a, double[] b, String metric) {
        if (metric.equals("correlation")) return correlationDistance(a, b);
        int used = 0, union = 0;
        double d = 0;
        for (int i = 0; i < a.length; i++) {
            double x = a[i], y = b[i];
            if (Double.isNaN(x) || Double.isNaN(y)) continue;
            double abs = Math.abs(x - y);
            switch (metric) {
                case "manhattan" -> d += abs;
                case "maximum" -> d = Math.max(d, abs);
                case "canberra" -> {
                    double sum = Math.abs(x) + Math.abs(y);
                    if (sum <= Double.MIN_NORMAL && abs <= Double.MIN_NORMAL) continue;
                    d += abs / sum;
                }
                case "binary" -> {
                    if (x != 0 || y != 0) union++;
                    if ((x == 0) != (y == 0)) d++;
                }
                default -> d += abs * abs;
            }
            used++;
        }
        if (used == 0) return Double.NaN;
        if (metric.equals("binary")) return union == 0 ? 0 : d / union;
        if (metric.equals("maximum")) return d;
        if (used != a.length) d /= (double)used / a.length;
        return metric.equals("euclidean") || metric.equals("minkowski") ? Math.sqrt(d) : d;
    }

    private static double correlationDistance(double[] a, double[] b) {
        double xMean = PheatmapPreparation.mean(a, a.length), yMean = PheatmapPreparation.mean(b, b.length);
        double xx = 0, yy = 0, xy = 0;
        for (int i = 0; i < a.length; i++) {
            double x = a[i] - xMean, y = b[i] - yMean;
            xx += x*x;
            yy += y*y;
            xy += x*y;
        }
        double df = a.length - 1;
        double r = (xy / df) / (Math.sqrt(xx / df) * Math.sqrt(yy / df));
        return 1 - Math.max(-1, Math.min(1, r));
    }

    /** R's nearest neighbor is cached to the right and changes only on strict improvement. */
    private void refresh(int i) {
        best[i] = Double.POSITIVE_INFINITY;
        nearest[i] = -1;
        for (int j = i+1; j < n; j++) if (active[j] && dist[i][j-i-1] < best[i]) {
            nearest[i] = j;
            best[i] = dist[i][j-i-1];
        }
    }

    private PheatmapPreparation.Tree agglomerate() {
        double[] height = new double[n - 1];
        int[][] merge = new int[n-1][2];
        for (int step = 0; step < n-1; step++) {
            int i = -1;
            double d = Double.POSITIVE_INFINITY;
            for (int k = 0; k < n-1; k++) if (active[k] && best[k] < d) { i = k; d = best[k]; }
            if (i < 0) throw new IllegalArgumentException("Nonfinite updated clustering distance");
            int j = nearest[i];
            height[step] = method.equals("ward.D2") ? Math.sqrt(d) : d;
            int left = node[i], right = node[j];
            boolean swap = left > 0 && (right < 0 || right < left);
            merge[step][0] = swap ? right : left;
            merge[step][1] = swap ? left : right;
            active[j] = false;
            for (int k = 0; k < n; k++) if (active[k] && k != i) {
                int lo = Math.min(k, i), hi = Math.max(k, i);
                double a = dist[lo][hi-lo-1];
                double b = dist[Math.min(k,j)][Math.abs(k-j)-1];
                double u = update(a,b,d,size[i],size[j],size[k]);
                if (!Double.isFinite(u)) throw new IllegalArgumentException("Nonfinite updated clustering distance");
                dist[lo][hi-lo-1] = u;
                if (k < i && u < best[k]) { best[k] = u; nearest[k] = i; }
            }
            refresh(i);
            for (int k = 0; k < n-1; k++)
                if (active[k] && (nearest[k] == i || nearest[k] == j)) refresh(k);
            node[i] = step + 1;
            size[i] += size[j];
        }
        int[] stack = new int[n], order = new int[n];
        int depth = 1, pos = 0;
        stack[0] = n - 1;
        while (depth > 0) {
            int child = stack[--depth];
            if (child < 0) order[pos++] = -1 - child;
            else {
                stack[depth++] = merge[child-1][1];
                stack[depth++] = merge[child-1][0];
            }
        }
        return new PheatmapPreparation.Tree(merge, height, order);
    }

    private double update(double a, double b, double d, double ni, double nj, double nk) {
        return switch (method) {
            case "single" -> Math.min(a,b);
            case "complete" -> Math.max(a,b);
            case "average" -> (ni*a + nj*b) / (ni+nj);
            case "mcquitty" -> (a+b) / 2;
            case "median" -> ((a+b) - d/2) / 2;
            case "centroid" -> (ni*a + nj*b - ni*nj*d/(ni+nj))/(ni+nj);
            default -> ((ni+nk)*a + (nj+nk)*b - nk*d)/(ni+nj+nk);
        };
    }
}
