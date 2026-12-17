/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.ArrayList;
import java.util.BitSet;
import java.util.List;

/** Compact letter displays for a complete family of adjusted pairwise p-values. */
final class CompactLetters {
    private static final String ALPHABET = "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ";
    private static final int MAX_GROUPS = 256;
    private static final int MAX_COLUMNS = 4096;
    private static final long MAX_COMPARISONS = 64_000_000;

    private CompactLetters() {}

    /**
     * Piepho's insert-absorb algorithm without sweeping, as in multcompView::multcompLetters.
     * Groups share a letter exactly when their adjusted p-value is at least alpha.
     * Sharing a letter does not establish equivalence.
     */
    static List<String> assign(double[][] p, double alpha) throws IOException {
        validate(p, alpha);
        var all = new BitSet(p.length);
        all.set(0, p.length);
        var columns = new ArrayList<BitSet>();
        columns.add(all);
        var split = new ArrayList<BitSet>();
        long work = 0;
        for (int i = 0; i < p.length; i++) {
            for (int j = i + 1; j < p.length; j++) {
                if (p[i][j] >= alpha) continue;
                work += columns.size();
                split.clear();
                int kept = 0;
                for (BitSet column : columns) {
                    if (column.get(i) && column.get(j)) split.add(column);
                    else columns.set(kept++, column);
                }
                work += 2L * split.size() * kept;
                if (work > MAX_COMPARISONS) throw tooComplex();
                if (split.isEmpty()) continue;
                columns.subList(kept, columns.size()).clear();
                // The original columns are incomparable under inclusion. Children
                // dropping the same member remain incomparable, and those dropping
                // opposite members retain opposite endpoints. Only unsplit columns
                // can therefore absorb a child.
                for (BitSet column : split) {
                    BitSet other = (BitSet) column.clone();
                    column.clear(i);
                    other.clear(j);
                    insert(columns, kept, column);
                    insert(columns, kept, other);
                }
            }
        }

        columns.sort(CompactLetters::compareMembers);
        var labels = new StringBuilder[p.length];
        for (int i = 0; i < labels.length; i++) labels[i] = new StringBuilder();
        for (int c = 0; c < columns.size(); c++) {
            String letter = ".".repeat(c / ALPHABET.length()) + ALPHABET.charAt(c % ALPHABET.length());
            BitSet column = columns.get(c);
            for (int i = column.nextSetBit(0); i >= 0; i = column.nextSetBit(i + 1)) labels[i].append(letter);
        }
        var result = new ArrayList<String>(p.length);
        for (StringBuilder label : labels) result.add(label.toString());
        return List.copyOf(result);
    }

    private static void insert(List<BitSet> columns, int kept, BitSet child) throws IOException {
        for (int k = 0; k < kept; k++) {
            BitSet existing = columns.get(k);
            int bit = child.nextSetBit(0);
            while (bit >= 0 && existing.get(bit)) bit = child.nextSetBit(bit + 1);
            if (bit < 0) return;
        }
        if (columns.size() >= MAX_COLUMNS) throw tooComplex();
        columns.add(child);
    }

    private static int compareMembers(BitSet a, BitSet b) {
        int i = a.nextSetBit(0), j = b.nextSetBit(0);
        while (i == j && i >= 0) {
            i = a.nextSetBit(i + 1);
            j = b.nextSetBit(j + 1);
        }
        return Integer.compare(i, j);
    }

    private static IOException tooComplex() {
        return new IOException("Compact letter display exceeds the column or comparison limit. "
                + "Use the complete adjusted pairwise comparisons without a letter display.");
    }

    private static void validate(double[][] p, double alpha) throws IOException {
        if (!(alpha > 0 && alpha < 1)) throw new IOException("Specify alpha strictly between 0 and 1.");
        if (p == null || p.length < 2 || p.length > MAX_GROUPS)
            throw new IOException("Supply a complete compact letter family of 2 to " + MAX_GROUPS + " groups.");
        for (int i = 0; i < p.length; i++) {
            if (p[i] == null || p[i].length != p.length)
                throw new IOException("Supply a square matrix of adjusted p-values.");
            if (p[i][i] != 1) throw new IOException("Set every diagonal p-value to 1.");
            for (int j = 0; j < i; j++) {
                if (!(p[i][j] >= 0 && p[i][j] <= 1) || p[i][j] != p[j][i])
                    throw new IOException("Supply symmetric finite adjusted p-values in [0,1] for groups "
                            + (j + 1) + " and " + (i + 1) + ".");
            }
        }
    }
}
