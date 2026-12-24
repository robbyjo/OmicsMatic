/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.Arrays;
import java.util.Comparator;
import jdistlib.Normal;

/** Cell-level Scanpy Wilcoxon contrasts. No continuity correction or exact-test switch. */
public final class ScanpyWilcoxon {
    public static final int REST = -1;
    public enum Scale { LOG_MEAN, LINEAR_MEAN, AS_IS }
    public record Result(double score, double p, double log2FoldChange,
                         double fraction, double referenceFraction, boolean constant) {}
    private record Observation(double x, int group) {}
    private final int[] sizes;
    private final int[] targets;
    private final int reference;
    private final int total;
    private final boolean tieCorrect;
    private final Scale scale;
    private final double logBase;

    /**
     * For REST every non-target cell contributes to the comparator. For a named
     * reference each target is separately reranked with that reference.
     * LOG_MEAN inverts the log1p of the mean, LINEAR_MEAN inverts before averaging.
     * AS_IS permits signed values and returns NaN for the unavailable log ratio.
     */
    public ScanpyWilcoxon(int[] sizes, int[] targets, int reference, boolean tieCorrect,
                           Scale scale, double base) {
        this.sizes = sizes.clone();
        this.targets = targets.clone();
        this.reference = reference;
        this.tieCorrect = tieCorrect;
        this.scale = java.util.Objects.requireNonNull(scale);
        if (!(base > 1) || !Double.isFinite(base)) throw new IllegalArgumentException("Log base must be finite and >1");
        logBase = Math.log(base);
        if (reference < REST || reference >= sizes.length || targets.length == 0)
            throw new IllegalArgumentException("Select a target and an existing reference or rest");
        int n = 0;
        for (int size : sizes) {
            if (size < 1) throw new IllegalArgumentException("Empty cell group");
            n = Math.addExact(n, size);
        }
        total = n;
        if (reference != REST && sizes[reference] < 2)
            throw new IllegalArgumentException("Named reference requires at least two cells");
        boolean[] seen = new boolean[sizes.length];
        for (int target : targets) {
            if (target < 0 || target >= sizes.length || seen[target] || target == reference)
                throw new IllegalArgumentException("Select distinct targets different from the reference");
            if (sizes[target] < 2 || sizes[target] == n)
                throw new IllegalArgumentException("Need at least two cells per target and a nonempty comparison");
            seen[target] = true;
        }
    }

    /** One value/group pair per stored cell. All missing entries represent zero. */
    public Result[] rank(double[] values, int[] groups) {
        if (values.length != groups.length) throw new IllegalArgumentException("Mismatched arrays");
        int[] stored = new int[sizes.length];
        int[] nz = new int[sizes.length];
        Observation[] obs = new Observation[values.length];
        int count = 0;
        for (int i = 0; i < values.length; i++) {
            int g = groups[i];
            if (g < 0 || g >= sizes.length || ++stored[g] > sizes[g])
                throw new IllegalArgumentException("Cell count exceeds or disagrees with group sizes");
            double x = values[i];
            if (!Double.isFinite(x) || (scale != Scale.AS_IS && x < 0))
                throw new IllegalArgumentException("Supply finite log1p values >=0 or select --scale as-is for signed data");
            if (x != 0) {
                nz[g]++;
                obs[count++] = new Observation(x, g);
            }
        }
        Arrays.sort(obs, 0, count, Comparator.comparingDouble(Observation::x));
        double[] sum = new double[sizes.length];
        if (scale != Scale.AS_IS) {
            for (int i = 0; i < count; i++) {
                Observation v = obs[i];
                sum[v.group] += scale == Scale.LINEAR_MEAN ? Math.expm1(v.x * logBase) : v.x;
            }
        }
        // Sum the other groups directly. Subtracting a dominant group's total
        // from the grand total can erase the entire reference signal.
        double[] other = new double[sizes.length];
        double left = 0, right = 0;
        for (int g = 0; g < sizes.length; g++) {
            int h = sizes.length - 1 - g;
            other[g] += left;
            other[h] += right;
            left += sum[g];
            right += sum[h];
        }
        Result[] results = new Result[targets.length];
        Ranks pooled = reference == REST ? ranks(obs, count, nz, REST) : null;
        for (int i = 0; i < targets.length; i++) {
            int t = targets[i];
            Ranks r = pooled == null ? ranks(obs, count, nz, t) : pooled;
            int a = sizes[t], b = reference == REST ? total - a : sizes[reference];
            int refNZ = reference == REST ? count - nz[t] : nz[reference];
            double n = a + b;
            double correction = tieCorrect ? 1 - r.ties / (n * n * n - n) : 1;
            double z = r.constant ? 0 : (r.sums[t] - a * (n + 1) / 2)
                    / Math.sqrt(correction * a * b * (n + 1) / 12);
            if (!Double.isFinite(z)) throw new IllegalArgumentException("Invalid rank variance");
            double p = 2 * Normal.cumulative(Math.abs(z), 0, 1, false, false);
            double fc = Double.NaN;
            if (scale != Scale.AS_IS) {
                double u = mean(sum[t], a);
                double v = mean(reference == REST ? other[t] : sum[reference], b);
                fc = Math.log((u + 1e-9) / (v + 1e-9)) / Math.log(2);
                if (!Double.isFinite(fc)) throw new IllegalArgumentException("Log fold change overflow. Check input scale and base");
            }
            results[i] = new Result(z, p, fc, (double) nz[t] / a, (double) refNZ / b, r.constant);
        }
        return results;
    }

    private double mean(double sum, int n) {
        return scale == Scale.LOG_MEAN ? Math.expm1(sum / n * logBase) : sum / n;
    }

    private record Ranks(double[] sums, double ties, boolean constant) {}

    // Insert one synthetic zero block between negative and positive observations.
    // For a named reference, ignore other cells both in block lengths and ranks.
    private Ranks ranks(Observation[] obs, int count, int[] nz, int target) {
        double[] sums = new double[sizes.length];
        int zeros = target == REST ? total - count
                : sizes[target] - nz[target] + sizes[reference] - nz[reference];
        int offset = 0, blocks = 0, i = 0;
        double ties = 0;
        while (i < count || zeros > 0) {
            int length;
            if (zeros > 0 && (i == count || obs[i].x > 0)) {
                length = zeros;
                zeros = 0;
                double mid = offset + (length + 1.0) / 2;
                for (int g = 0; g < sizes.length; g++)
                    if (target == REST || g == target) sums[g] += (sizes[g] - nz[g]) * mid;
            } else {
                int start = i;
                length = 0;
                while (i < count && obs[i].x == obs[start].x) {
                    int g = obs[i++].group;
                    if (target == REST || g == target || g == reference) length++;
                }
                if (length == 0) continue;
                double mid = offset + (length + 1.0) / 2;
                for (int j = start; j < i; j++) {
                    int g = obs[j].group;
                    if (target == REST || g == target) sums[g] += mid;
                }
            }
            double k = length;
            ties += k * k * k - k;
            offset += length;
            blocks++;
        }
        return new Ranks(sums, ties, blocks == 1);
    }

    /** Whole-family adjustment in original gene order. */
    public static double[] adjust(double[] p, boolean bonferroni) {
        double[] q = new double[p.length];
        Integer[] order = new Integer[p.length];
        for (int i = 0; i < p.length; i++) {
            if (!(p[i] >= 0 && p[i] <= 1)) throw new IllegalArgumentException("Invalid p-value");
            order[i] = i;
            q[i] = Math.min(1, p[i] * p.length);
        }
        if (!bonferroni) {
            Arrays.sort(order, Comparator.comparingDouble(i -> p[i]));
            double min = 1;
            for (int i = order.length - 1; i >= 0; i--) {
                int j = order[i];
                q[j] = min = Math.min(min, p[j] * p.length / (i + 1));
            }
        }
        return q;
    }
}
