/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.Arrays;
import java.util.Objects;

/**
 * Native selection from an already computed, complete scran variance table.
 *
 * <p>Implements {@code getTopHVGs}, R/getTopHVGs.R in scran 1.28.2, 1.30.2
 * and 1.34.0 (Aaron Lun, GPL-3). This does not compute modelGeneVar, fit a
 * variance trend or consume a SingleCellExperiment. Supply the complete
 * variation column and, when requested, its aligned FDR column.</p>
 *
 * <p>The variation filter is strict; the FDR filter is inclusive. Proportions
 * apply to the population surviving both filters. Sorting is stable and
 * descending, with missing variation last when its filter is disabled.
 * NaN represents either R NA_real_ or NaN. Infinities and signed zero retain
 * their original comparison semantics. No input value or identifier is
 * changed. Neither missing results nor a negative biological variance is
 * interpreted as biological absence.</p>
 */
public final class ScranHvgSelection {
    private ScranHvgSelection() { }

    /**
     * Null disables the corresponding option. Defaults are no count limit,
     * no proportional limit, variation &gt; 0 and no FDR filter.
     *
     * <p>The source uses max(n, round(prop * survivingRows)), with ties-to-even
     * rounding. Its negative head count excludes that many entries from the
     * sorted tail; this behavior is preserved. No range repair or clamping of
     * the supplied proportion, variation or FDR values is performed. A finite
     * proportion and non-NaN thresholds are required; an undefined requested
     * count is an error, not a successful empty selection.</p>
     */
    public record Options(Integer n, Double proportion, Double varianceThreshold,
                          Double fdrThreshold) {
        public Options {
            if (proportion != null && !Double.isFinite(proportion))
                throw new IllegalArgumentException("A finite scran proportion is required");
            if (varianceThreshold != null && Double.isNaN(varianceThreshold))
                throw new IllegalArgumentException("A nonmissing variation threshold is required");
            if (fdrThreshold != null && Double.isNaN(fdrThreshold))
                throw new IllegalArgumentException("A nonmissing FDR threshold is required");
        }

        public static Options defaults() {
            return new Options(null, null, 0.0, null);
        }
    }

    /**
     * Returns zero-based indices in the original table, in original scran
     * selection order. Arrays are never modified. FDR may be null if its
     * filter is disabled; an FDR array, when supplied, must cover every row.
     */
    public static int[] indices(double[] variation, double[] fdr, Options options) {
        Objects.requireNonNull(variation, "complete variation column");
        Objects.requireNonNull(options, "options");
        if (fdr != null && fdr.length != variation.length)
            throw new IllegalArgumentException("FDR and variation must describe the same complete rows");
        if (options.fdrThreshold() != null && fdr == null)
            throw new IllegalArgumentException("FDR filtering requires the complete aligned FDR column");

        int[] survivors = new int[variation.length];
        int size = 0;
        for (int i = 0; i < variation.length; i++) {
            if (options.fdrThreshold() != null
                    && (Double.isNaN(fdr[i]) || !(fdr[i] <= options.fdrThreshold()))) continue;
            if (options.varianceThreshold() != null
                    && (Double.isNaN(variation[i])
                        || !(variation[i] > options.varianceThreshold()))) continue;
            survivors[size++] = i;
        }
        // Primitive stable merge sort avoids boxing an entire large gene table.
        stableOrder(survivors, new int[size], 0, size, variation);
        int selected = size;
        if (options.n() != null || options.proportion() != null) {
            double requested = options.n() == null ? Double.NEGATIVE_INFINITY : options.n();
            if (options.proportion() != null) {
                double proportional = Math.rint(options.proportion() * size);
                requested = Math.max(requested, proportional);
            }
            if (!Double.isFinite(requested))
                throw new IllegalArgumentException("Original scran requested head count is undefined or nonfinite");
            double count = requested < 0 ? Math.max(size + requested, 0) : Math.min(requested, size);
            selected = (int) count;
        }
        return Arrays.copyOf(survivors, selected);
    }

    /**
     * Returns original names at the selected indices, preserving their exact
     * bytes as Java strings, duplicates, empty strings and null entries.
     * Names are supplied explicitly; no identifiers are invented or repaired.
     */
    public static String[] names(String[] rowNames, double[] variation,
                                 double[] fdr, Options options) {
        Objects.requireNonNull(rowNames, "explicit original row names");
        Objects.requireNonNull(variation, "complete variation column");
        if (rowNames.length != variation.length)
            throw new IllegalArgumentException("Names must cover the complete variance table");
        int[] selected = indices(variation, fdr, options);
        String[] result = new String[selected.length];
        for (int i = 0; i < result.length; i++) result[i] = rowNames[selected[i]];
        return result;
    }

    private static void stableOrder(int[] rows, int[] buffer, int start, int end,
                                    double[] values) {
        if (end - start < 2) return;
        int middle = start + (end - start) / 2;
        stableOrder(rows, buffer, start, middle, values);
        stableOrder(rows, buffer, middle, end, values);
        int left = start, right = middle, next = start;
        while (left < middle && right < end) {
            double a = values[rows[left]], b = values[rows[right]];
            boolean leftFirst = Double.isNaN(b) || (!Double.isNaN(a) && a >= b);
            buffer[next++] = rows[leftFirst ? left++ : right++];
        }
        while (left < middle) buffer[next++] = rows[left++];
        while (right < end) buffer[next++] = rows[right++];
        System.arraycopy(buffer, start, rows, start, end - start);
    }
}
