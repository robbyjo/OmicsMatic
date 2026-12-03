/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;

/** Property conservation as calculated by Jalview 2.11.3.2 for aligned proteins. */
public final class JalviewConservation {
    private JalviewConservation() { }

    private static final String RESIDUES = "ACDEFGHIKLMNPQRSTVWY";
    // Jalview ResidueProperties includes both absence and presence in its ten property tests.
    private static final String[] PROPERTIES = {
        "ILVCAGMFYWHKT", "VCAGDNSTP", "HKR", "ED", "HKRED",
        "FYWH", "ILV", "AGS", "P", "YWHKREQDNST"
    };
    private static final int ALL = (1 << PROPERTIES.length) - 1;
    private static final int[] MASKS = new int[RESIDUES.length()];
    static {
        for (int i = 0; i < MASKS.length; i++)
            for (int p = 0; p < PROPERTIES.length; p++)
                if (PROPERTIES[p].indexOf(RESIDUES.charAt(i)) >= 0) MASKS[i] |= 1 << p;
    }

    public static void write(MafftSequences.Data alignment, int maxGapPercent, int window, Path output) throws IOException {
        if (maxGapPercent < 0 || maxGapPercent > 100 || window < 1 || (window & 1) == 0)
            throw new IllegalArgumentException("Use a gap percentage from 0 to 100 and a positive odd window.");
        int width = alignment.columns();
        char[] symbols = new char[width];
        long[] prefix = new long[width + 1];
        int[] counts = new int[RESIDUES.length() + 2];
        for (int column = 0; column < width; column++) {
            Arrays.fill(counts, 0);
            int gaps = 0;
            char first = 0;
            boolean identical = true;
            for (MafftSequences.Row row : alignment.rows()) {
                char c = Character.toUpperCase(row.sequence().charAt(column));
                if (c == '-' || c == '.') gaps++;
                else if (first == 0) first = c;
                else if (first != c) identical = false;
                int index = RESIDUES.indexOf(c);
                // B is a distinct symbol in the upstream count pass. Other ambiguous
                // residues share the gap-property bucket, but remain residues in the identity pass.
                if (index < 0) index = c == 'B' ? RESIDUES.length() : RESIDUES.length() + 1;
                counts[index]++;
            }
            int height = alignment.rows().size();
            char symbol = '-';
            if ((100f * gaps) / height < maxGapPercent) {
                int threshold = (3 * height) / 100;
                int intersection = ALL, union = 0;
                boolean seen = false;
                for (int i = 0; i < counts.length; i++) {
                    if (counts[i] <= threshold) continue;
                    if (i == RESIDUES.length() && seen) {
                        // A missing B entry conflicts with every previously initialized property.
                        intersection = 0;
                        union = ALL;
                    } else {
                        int mask = i < MASKS.length ? MASKS[i] : ALL;
                        intersection &= mask;
                        union |= mask;
                    }
                    seen = true;
                }
                int conserved = seen ? PROPERTIES.length - Integer.bitCount(union ^ intersection) : 0;
                symbol = conserved < 10 ? (char) ('0' + conserved) : (identical ? '*' : '+');
            }
            symbols[column] = symbol;
            prefix[column + 1] = prefix[column] + value(symbol);
        }
        int radius = window / 2;
        try (BufferedWriter writer = Files.newBufferedWriter(output)) {
            writer.write("alignment_column\tsymbol\tscore\tcentered_window_mean\n");
            for (int i = 0; i < width; i++) {
                String mean = (i < radius || radius >= width - i) ? "NA"
                        : Double.toString((prefix[i + radius + 1] - prefix[i - radius]) / (double) window);
                writer.write((i + 1) + "\t" + symbols[i] + "\t" + value(symbols[i]) + "\t" + mean + "\n");
            }
        }
    }

    private static int value(char symbol) {
        return switch (symbol) {
            case '*' -> 11;
            case '+' -> 10;
            case '-' -> 0;
            default -> symbol - '0';
        };
    }
}
