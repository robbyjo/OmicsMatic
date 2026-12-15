/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import org.jlinalg.stats.NumpyRandomState;

/** The dense, unweighted KMeans++ and Lloyd initialization used by CPU Harmony-PyTorch. */
final class HarmonyPytorchKmeans {
    private HarmonyPytorchKmeans() {}

    static int numpyIndex(NumpyRandomState random, int maximum) {
        if (maximum == 0) return 0;
        int mask = -1 >>> Integer.numberOfLeadingZeros(maximum);
        int value;
        do value = random.nextInt() & mask; while (value > maximum);
        return value;
    }

    static float[][] fit(float[][] input, int k, NumpyRandomState random, String profile) {
        int n = input.length, p = input[0].length;
        float[] mean = new float[p];
        for (float[] row : input) for (int j = 0; j < p; j++) mean[j] += row[j];
        for (int j = 0; j < p; j++) mean[j] /= n;
        float[][] centered = new float[n][p];
        double variance = 0;
        for (int i = 0; i < n; i++) for (int j = 0; j < p; j++) {
            float value = input[i][j] - mean[j];
            centered[i][j] = value;
            variance += (double) value * value;
        }
        double tolerance = variance / n / p * 1e-4;
        float[][] best = null;
        int[] bestLabels = null;
        double bestInertia = Double.POSITIVE_INFINITY;
        for (int start = 0; start < 10; start++) {
            float[][] centers = seed(centered, k, random, profile);
            int[] labels = new int[n];
            Arrays.fill(labels, -1);
            for (int iter = 0; iter < 25; iter++) {
                float[][] next = new float[k][p];
                int[] sizes = new int[k];
                boolean unchanged = true;
                for (int i = 0; i < n; i++) {
                    int id = nearest(centered[i], centers);
                    if (id != labels[i]) unchanged = false;
                    labels[i] = id;
                    sizes[id]++;
                    for (int j = 0; j < p; j++) next[id][j] += centered[i][j];
                }
                relocateEmpty(centered, centers, labels, next, sizes);
                int largest = 0;
                for (int g = 1; g < k; g++) if (sizes[g] > sizes[largest]) largest = g;
                for (int g = 0; g < k; g++) if (sizes[g] > 0) {
                    float scale = 1f / sizes[g];
                    for (int j = 0; j < p; j++) next[g][j] *= scale;
                }
                for (int g = 0; g < k; g++) if (sizes[g] == 0) next[g] = next[largest].clone();
                double movement = 0;
                for (int g = 0; g < k; g++) movement += squared(centers[g], next[g]);
                centers = next;
                if (unchanged || movement <= tolerance) break;
            }
            double inertia = 0;
            for (int i = 0; i < n; i++) {
                labels[i] = nearest(centered[i], centers);
                inertia += squared(centered[i], centers[labels[i]]);
            }
            if (best == null || inertia < bestInertia && !samePartition(labels, bestLabels, k)) {
                bestInertia = inertia;
                best = centers;
                bestLabels = labels;
            }
        }
        for (float[] row : best) for (int j = 0; j < p; j++) row[j] += mean[j];
        return best;
    }

    private static void relocateEmpty(float[][] x, float[][] centers, int[] labels, float[][] sums, int[] sizes) {
        int empty = 0;
        for (int size : sizes) if (size == 0) empty++;
        if (empty == 0) return;
        double[] dist = new double[x.length];
        for (int i = 0; i < x.length; i++) dist[i] = squared(x[i], centers[labels[i]]);
        for (int cluster = 0; cluster < sizes.length; cluster++) {
            if (sizes[cluster] != 0) continue;
            int far = 0;
            for (int i = 1; i < dist.length; i++) if (dist[i] > dist[far]) far = i;
            if (dist[far] <= 0) break;
            dist[far] = -1;
            int old = labels[far];
            for (int j = 0; j < x[far].length; j++) {
                sums[old][j] -= x[far][j];
                sums[cluster][j] = x[far][j];
            }
            sizes[old]--;
            sizes[cluster] = 1;
        }
    }

    private static boolean samePartition(int[] a, int[] b, int k) {
        int[] mapping = new int[k];
        Arrays.fill(mapping, -1);
        for (int i = 0; i < a.length; i++) {
            if (mapping[a[i]] < 0) mapping[a[i]] = b[i];
            else if (mapping[a[i]] != b[i]) return false;
        }
        return true;
    }

    private static float[][] seed(float[][] x, int k, NumpyRandomState random, String profile) {
        int n = x.length;
        int first = profile.equals("legacy") ? numpyIndex(random, n - 1) : (int) (random.uniform() * n);
        float[][] centers = new float[k][];
        centers[0] = x[first].clone();
        float[] best = new float[n];
        for (int i = 0; i < n; i++) best[i] = (float) squared(x[i], centers[0]);
        int trials = 2 + (int) Math.log(k);
        for (int g = 1; g < k; g++) {
            double[] cumulative = new double[n];
            double sum = 0;
            for (int i = 0; i < n; i++) cumulative[i] = sum += best[i];
            double winningPotential = Double.POSITIVE_INFINITY;
            int winner = -1;
            for (int trial = 0; trial < trials; trial++) {
                double pos = random.uniform() * sum;
                int lo = 0, hi = n - 1;
                while (lo < hi) {
                    int mid = (lo + hi) >>> 1;
                    if (cumulative[mid] < pos) lo = mid + 1;
                    else hi = mid;
                }
                double potential = 0;
                for (int i = 0; i < n; i++) potential += Math.min(best[i], (float) squared(x[i], x[lo]));
                if (potential < winningPotential) { winningPotential = potential; winner = lo; }
            }
            centers[g] = x[winner].clone();
            for (int i = 0; i < n; i++) best[i] = Math.min(best[i], (float) squared(x[i], centers[g]));
        }
        return centers;
    }

    private static int nearest(float[] row, float[][] centers) {
        int result = 0;
        double best = squared(row, centers[0]);
        for (int g = 1; g < centers.length; g++) {
            double d = squared(row, centers[g]);
            if (d < best) { result = g; best = d; }
        }
        return result;
    }

    private static double squared(float[] a, float[] b) {
        double sum = 0;
        for (int j = 0; j < a.length; j++) {
            double d = (double) a[j] - b[j];
            sum += d * d;
        }
        return sum;
    }
}
