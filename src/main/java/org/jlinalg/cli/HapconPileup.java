/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;

/** Counts bases in one single-sample samtools pileup column. */
final class HapconPileup {
    private HapconPileup() {}
    static int base(char ch) { return "ACGT".indexOf(Character.toUpperCase(ch)); }

    static int[] counts(String bases, char reference, int depth, boolean legacy) throws IOException {
        int[] result = new int[4];
        if (depth == 0) return result;
        int observations = 0;
        for (int i = 0; i < bases.length(); i++) {
            char ch = bases.charAt(i);
            if (ch == '+' || (!legacy && ch == '-')) {
                int start = i + 1, end = start;
                while (end < bases.length() && Character.isDigit(bases.charAt(end))) end++;
                if (start == end) throw new IOException("Missing pileup indel length");
                int length = Integer.parseInt(bases.substring(start, end));
                if (length < 1 || length > bases.length() - end) throw new IOException("Incomplete pileup indel sequence");
                i = end + length - 1;
                continue;
            }
            if (legacy) {
                int allele = base(ch);
                if (allele >= 0) result[allele]++;
                continue;
            }
            if (ch == '^') {
                if (++i >= bases.length()) throw new IOException("Missing mapping-quality character after ^");
                continue;
            }
            if (ch == '$') continue;
            if (ch == '.' || ch == ',') ch = reference;
            int allele = base(ch);
            if (allele >= 0) result[allele]++;
            else if ("Nn*#<>".indexOf(ch) < 0) throw new IOException("Unknown pileup base symbol " + ch);
            observations++;
        }
        if (!legacy && observations != depth) throw new IOException("Read depth differs from the number of pileup bases");
        return result;
    }
}
