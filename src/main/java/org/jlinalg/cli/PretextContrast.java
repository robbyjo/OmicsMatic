/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import java.util.List;
import java.util.Map;

/**
 * One already-binned symmetric image. Each char holds an unsigned 16-bit pixel
 * at (row, row + offset). All image arithmetic uses binary32 in source order.
 * See PretextMap 0.1.9, PretextMap.cpp lines 1473–1690 and 1800.
 */
final class PretextContrast {
    private static final int TARGET = 32768;
    private static final int BINS = 256;
    private final char[][] rows;
    private final Map<String, Object> audit;
    private final List<String> warnings;

    PretextContrast(char[][] rows, Map<String, Object> audit, List<String> warnings) {
        this.rows = rows;
        this.audit = audit;
        this.warnings = warnings;
    }

    private boolean undefined(String reason) {
        warnings.add(0, "NO_RESULT. " + reason +
                " Check the counts, especially the range and number of distinct nonzero off-diagonal pairs.");
        return false;
    }

    private void normalize() {
        int[] maxima = new int[rows.length];
        float[] scale = new float[rows.length];
        for (int i = 0; i < rows.length; i++) {
            char[] row = rows[i];
            for (int k = 0; k < row.length; k++) {
                maxima[i] = Math.max(maxima[i], row[k]);
                maxima[i + k] = Math.max(maxima[i + k], row[k]);
            }
        }
        long empty = Arrays.stream(maxima).filter(v -> v == 0).count();
        audit.put("empty_bins", empty);
        if (empty > 0) warnings.add("WARNING. " + empty +
                " empty bins retained. Check coverage before interpreting the display.");

        // The source tests the iteration counter after the pass, with post-increment.
        int passes = 0;
        float error;
        do {
            for (int i = 0; i < rows.length; i++)
                scale[i] = maxima[i] == 0 ? 1f : 1f / (float) Math.sqrt(maxima[i]);
            Arrays.fill(maxima, 0);
            for (int i = 0; i < rows.length; i++) {
                char[] row = rows[i];
                for (int k = 0; k < row.length; k++) {
                    int value = (int) (row[k] * scale[i] * scale[i + k] * TARGET);
                    row[k] = (char) value;
                    maxima[i] = Math.max(maxima[i], value);
                    maxima[i + k] = Math.max(maxima[i + k], value);
                }
            }
            error = 0;
            for (int max : maxima) {
                if (max != 0) error = Math.max(error, Math.abs(TARGET - max) / (float) TARGET);
            }
            passes++;
        } while (error > 1e-4f && passes < 129);
        audit.put("normalization_passes", passes);
        audit.put("max_relative_error", (double) error);
        if (error > 1e-4f) warnings.add("WARNING. Normalization reached its limit. Review row maxima before using the image.");
    }

    // Collapse each adjacent pair of source bits to their logical OR.
    private static int fold(int n) {
        int v = (n | (n >>> 1)) & 0x5555;
        v = (v | (v >>> 1)) & 0x3333;
        v = (v | (v >>> 2)) & 0x0f0f;
        return (v | (v >>> 4)) & 255;
    }

    boolean apply() {
        normalize();
        int min = BINS, max = 0, pairs = 0;
        for (char[] row : rows) {
            for (int k = 0; k < row.length; k++) {
                int value = fold(row[k]);
                row[k] = (char) value;
                if (k != 0 && value != 0) {
                    min = Math.min(min, value);
                    max = Math.max(max, value);
                    pairs++;
                }
            }
        }
        audit.put("nonzero_pairs_after_normalization", pairs);
        if (pairs == 0) return undefined("No positive off-diagonal counts survived normalization.");
        if (max == min) return undefined("All positive off-diagonal intensities fold to one value.");
        int cutoff = (int) (3f * pairs / BINS + 0.5f);
        audit.put("histogram_cutoff", cutoff);
        if (cutoff == 0) return undefined("The histogram cutoff is zero. At least 43 nonzero pairs must survive normalization.");

        int[] table = new int[BINS];
        float scale = 254f / (max - min);
        for (char[] row : rows) {
            for (int k = 0; k < row.length; k++) {
                if (row[k] == 0) continue;
                int scaled = (int) ((row[k] - min) * scale);
                if (scaled < 0) return undefined("A positive diagonal lies below the off-diagonal range and cannot be converted to unsigned pixels.");
                row[k] = (char) (1 + Math.min(scaled, 254));
                if (k > 0) table[row[k]]++;
            }
        }
        if (!equalize(table, cutoff)) return undefined("The clipped histogram cannot define a transfer function.");

        // Zero cells participate in this second off-diagonal range.
        min = 255;
        max = 0;
        for (char[] row : rows) {
            for (int k = 0; k < row.length; k++) {
                row[k] = (char) table[row[k]];
                if (k != 0) {
                    min = Math.min(min, row[k]);
                    max = Math.max(max, row[k]);
                }
            }
        }
        if (max == min) return undefined("Histogram equalization left a constant off-diagonal range.");
        scale = 255f / (max - min);
        int wrapped = 0;
        for (char[] row : rows) {
            for (int k = 0; k < row.length; k++) {
                if (row[k] == 0) continue;
                int value = (int) ((row[k] - min) * scale);
                if (value < 0) return undefined("A diagonal maps below zero during final unsigned conversion.");
                if (value > 255) wrapped++;
                row[k] = (char) (value & 255); // Byte passed to the texture encoder.
            }
        }
        audit.put("diagonal_byte_wraps", wrapped);
        if (wrapped != 0) warnings.add("WARNING. " + wrapped +
                " diagonal levels exceeded 255. The original byte conversion wraps them. Inspect the counts before interpreting the diagonal.");
        return true;
    }

    private static boolean equalize(int[] table, int cutoff) {
        int low = 0, high = cutoff, excess = 0;
        while (high - low > 1) {
            int test = (low + high) / 2;
            excess = 0;
            for (int value : table) excess += Math.max(value - test, 0);
            if (excess > (cutoff - test) * BINS) high = test;
            else low = test;
        }
        // PretextMap uses excess from the last probe, even if it moved high.
        int pivot = low + (int) ((float) excess / BINS + 0.5f);
        if (pivot > cutoff) return false;
        int total = 0;
        for (int i = 0; i < BINS; i++) {
            total += table[i] < pivot ? table[i] + cutoff - pivot : cutoff;
            table[i] = total;
        }
        if (total == 0) return false;
        for (int i = 0; i < BINS; i++) table[i] = (int) (table[i] * 255f / total + 0.5f);
        return true;
    }
}
