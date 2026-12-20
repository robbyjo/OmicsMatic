/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.util.Arrays;
import java.util.concurrent.CancellationException;
import jdistlib.Normal;

/**
 * Two-sided independent-sample rank sum for the Seurat 5.6.0 base R 4.6.1
 * profile. Uses full precision for ranks. R's upper-tail subtraction can
 * lose precision, including returning zero for a nonzero probability.
 */
public final class SeuratWilcoxon {
    private SeuratWilcoxon() {}

    /** U counts first-group wins plus half the cross-group ties. */
    public record Result(double u, double p, boolean exact, boolean ties) {}

    /** Both samples must be finite and nonempty. No imputation or rank rounding. */
    public static Result test(double[] x, double[] y) {
        double[] a = sorted(x), b = sorted(y);
        int m = a.length, n = b.length;
        boolean exact = m < 50 && n < 50;
        int[] ranks = exact ? new int[m + n] : null;
        int i = 0, j = 0;
        double rankSum = 0, tieTerm = 0;
        while (i < m || j < n) {
            double v = j == n || (i < m && a[i] <= b[j]) ? a[i] : b[j];
            int left = i, right = j;
            while (i < m && a[i] == v) i++;
            while (j < n && b[j] == v) j++;
            double size = (i - left) + (double)(j - right);
            double twiceRank = 2.0 * (left + (double)right) + size + 1;
            rankSum += (i - left) * twiceRank / 2;
            tieTerm += size * (size * size - 1);
            if (exact) Arrays.fill(ranks, left + right, i + j, (int)twiceRank);
        }
        double u = rankSum - m * (m + 1.0) / 2;
        boolean ties = tieTerm != 0;
        if (exact) return new Result(u, conditional(ranks, m, (int)(rankSum * 2), ties), true, ties);
        double total = m + (double)n, pairs = m * (double)n;
        double variance = pairs / 12 * (total + 1 - tieTerm / (total * (total - 1)));
        if (variance <= 0) return new Result(u, Double.NaN, false, ties);
        double centered = u - pairs / 2;
        double z = (centered - Math.signum(centered) * .5) / Math.sqrt(variance);
        // Deliberately retain this version's directional upper-tail cancellation.
        double lower = Normal.cumulative(z, 0, 1, true, false);
        return new Result(u, 2 * Math.min(lower, 1 - lower), false, ties);
    }

    private static double[] sorted(double[] values) {
        if (values == null || values.length == 0)
            throw new IllegalArgumentException("A rank test needs two nonempty samples");
        double[] copy = values.clone();
        for (double v : copy) if (!Double.isFinite(v))
            throw new IllegalArgumentException("Rank test requires finite observations");
        Arrays.sort(copy);
        return copy;
    }

    // ways[k][s] counts k-element subsets with doubled pooled rank sum s.
    // Updating k downward makes equal observations distinct, each used once.
    private static double conditional(int[] ranks, int m, int observed, boolean ties) {
        int count = ranks.length;
        int[] lo = new int[m + 1], hi = new int[m + 1];
        double[][] ways = new double[m + 1][];
        ways[0] = new double[]{1};
        for (int k = 1; k <= m; k++) {
            lo[k] = lo[k - 1] + ranks[k - 1];
            hi[k] = hi[k - 1] + ranks[count - k];
            ways[k] = new double[hi[k] + 1];
        }
        int step = 2;
        for (int r : ranks) if ((r & 1) != 0) step = 1;
        for (int i = 0; i < count; i++) {
            if (Thread.currentThread().isInterrupted()) throw new CancellationException("Rank test interrupted");
            int max = 0;
            int last = Math.min(m, i + 1);
            for (int k = 1; k < last; k++) max += ranks[i - k];
            for (int k = last; k >= Math.max(1, m - (count - i - 1)); k--) {
                double[] current = ways[k], previous = ways[k - 1];
                for (int s = lo[k - 1]; s <= max; s += step)
                    current[s + ranks[i]] += previous[s];
                if (k > 1) max -= ranks[i - k + 1];
            }
        }
        double[] frequencies = ways[m];
        // The tied permutation distribution in R 4.6.1 uses a sequential
        // double sum, then a separate high-precision CDF accumulation.
        // Compensating the first sum changes small upper-tail probabilities.
        double total = 0;
        if (ties) {
            for (double weight : frequencies) total += weight;
        } else {
            total = Arrays.stream(frequencies).sum();
        }
        double lower, upper;
        if (ties) {
            // The tied R routine normalizes each mass before summing the CDF.
            for (int s = lo[m]; s <= hi[m]; s++) frequencies[s] /= total;
            lower = Arrays.stream(frequencies, lo[m], observed + 1).sum();
            upper = 1 - Arrays.stream(frequencies, lo[m], observed).sum();
        } else {
            lower = Arrays.stream(frequencies, lo[m], observed + 1).sum() / total;
            upper = Arrays.stream(frequencies, observed, hi[m] + 1).sum() / total;
        }
        return Math.min(1, 2 * Math.min(lower, upper));
    }
}
