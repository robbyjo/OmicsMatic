/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.ArrayList;
import java.util.List;
import java.util.Objects;

/** P191 Fig. S7 prevalence by calibrated score, matching notebook h, cell 97 (zero based). */
public final class PgsDeciles {
    private PgsDeciles() {}

    /** One occupied, one-based decile. The study's normal interval is deliberately unclipped. */
    public record Bin(int decile, double mean, int cases, int total, double prevalence,
                      double se, double lower, double upper) {}

    /**
     * Filter incomplete score/phenotype pairs before applying dplyr ntile(score, 10).
     * Use NaN for a missing score and -1 for an unknown phenotype (0 control, 1 case).
     * Equal scores may cross a bin boundary. Input order breaks ties, including signed zeros.
     * Returns an empty list if no pairs are complete. Neither input is modified.
     */
    public static List<Bin> summarize(double[] scores, int[] cases) {
        Objects.requireNonNull(scores, "scores");
        Objects.requireNonNull(cases, "cases");
        if (scores.length != cases.length)
            throw new IllegalArgumentException("Supply one phenotype per score");
        int n = 0;
        for (int i = 0; i < scores.length; i++) {
            if (cases[i] < -1 || cases[i] > 1)
                throw new IllegalArgumentException("Expected -1, 0 or 1 for the phenotype at row " + (i + 1));
            if (Double.isInfinite(scores[i]))
                throw new IllegalArgumentException("Infinite score at row " + (i + 1));
            if (cases[i] != -1 && !Double.isNaN(scores[i])) n++;
        }
        if (n == 0) return List.of();

        // Only complete row indices are sorted. The merge buffer holds at most half of them.
        long bytes = Integer.BYTES * ((long) n + n / 2);
        if (bytes > Runtime.getRuntime().maxMemory() / 4)
            throw new IllegalArgumentException("Decile sort exceeds the heap budget. Increase -Xmx for this roster");
        int[] order = new int[n];
        for (int i = 0, j = 0; i < scores.length; i++)
            if (cases[i] != -1 && !Double.isNaN(scores[i])) order[j++] = i;
        sort(scores, order, new int[n / 2], 0, n);

        var bins = new ArrayList<Bin>(10);
        int start = 0;
        for (int k = 0; start < n; k++) {
            int size = n / 10 + (k < n % 10 ? 1 : 0);
            int end = start + size;
            int count = 0;
            for (int i = start; i < end; i++) count += cases[order[i]];
            double p = (double) count / size;
            double se = Math.sqrt(p * (1 - p) / size);
            bins.add(new Bin(k + 1, mean(scores, order, start, end), count, size,
                    p, se, p - 1.96 * se, p + 1.96 * se));
            start = end;
        }
        return List.copyOf(bins);
    }

    private static void sort(double[] scores, int[] order, int[] left, int start, int end) {
        if (end - start < 2) return;
        int mid = start + (end - start) / 2;
        sort(scores, order, left, start, mid);
        sort(scores, order, left, mid, end);
        if (scores[order[mid - 1]] <= scores[order[mid]]) return;
        int len = mid - start;
        System.arraycopy(order, start, left, 0, len);
        int i = 0, j = mid, dest = start;
        while (i < len && j < end)
            order[dest++] = scores[left[i]] <= scores[order[j]] ? left[i++] : order[j++];
        System.arraycopy(left, i, order, dest, len - i);
    }

    private static double mean(double[] scores, int[] order, int start, int end) {
        // Compensate for cancellation and keep the sum finite for extreme but finite scores.
        int n = end - start;
        double largest = Math.max(Math.abs(scores[order[start]]), Math.abs(scores[order[end - 1]]));
        double scale = largest >= Double.MAX_VALUE / n ? largest : 1;
        double sum = 0, correction = 0;
        for (int i = start; i < end; i++) {
            double x = scores[order[i]] / scale;
            double next = sum + x;
            correction += Math.abs(sum) >= Math.abs(x) ? (sum - next) + x : (x - next) + sum;
            sum = next;
        }
        return ((sum + correction) / n) * scale;
    }
}
