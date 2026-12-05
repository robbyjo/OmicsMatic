/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.omics.contact;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.Reader;
import java.util.LinkedHashMap;
import java.util.Map;

/** Per-chromosome counts from the seven mapped fields of the HiC-Pro pairix projection. */
public final class ChromosomeContactCounts {
    private ChromosomeContactCounts() { }

    public record Counts(long cis, long transFirst, long transSecond, long cisDiagonalContacts) {
        public Counts(long cis, long transFirst, long transSecond) {
            this(cis, transFirst, transSecond, -1);
        }

        /** Total of every cell of the symmetric, unbalanced cis matrix for this chromosome. */
        public long cisMatrixRowSum() {
            if (cisDiagonalContacts < 0) throw new IllegalStateException("Supply a bin size to compute a matrix sum");
            return Math.addExact(cis, cis - cisDiagonalContacts);
        }

        public long trans() { return Math.addExact(transFirst, transSecond); }
    }

    /** Counts every record once. A trans contact touches two distinct chromosomes. */
    public static Map<String, Counts> count(Reader input) throws IOException {
        return accumulate(input, 0);
    }

    /** Bins one-based coordinates at a fixed width before counting diagonal cis contacts. */
    public static Map<String, Counts> count(Reader input, long binSize) throws IOException {
        if (binSize <= 0) throw new IllegalArgumentException("Bin size must be a positive integer");
        return accumulate(input, binSize);
    }

    private static Map<String, Counts> accumulate(Reader input, long binSize) throws IOException {
        var reader = input instanceof BufferedReader buffered ? buffered : new BufferedReader(input);
        var counts = new LinkedHashMap<String, long[]>();
        long lineNumber = 0;
        boolean declared = false;
        String line;
        while ((line = reader.readLine()) != null) {
            lineNumber++;
            if (line.startsWith("#")) {
                if (!counts.isEmpty())
                    throw new IOException("Unexpected header after the first contact on line " + lineNumber);
                if (line.startsWith("#columns:")) {
                    String columns = line.substring(9).strip().replaceAll("\\s+", " ");
                    if (declared || !(columns.equals("readID chr1 pos1 chr2 pos2 strand1 strand2")
                            || columns.equals("readID chrom1 pos1 chrom2 pos2 strand1 strand2")))
                        throw new IOException("Expected the seven mapped pairs columns on line " + lineNumber);
                    declared = true;
                }
                continue;
            }
            String[] f = line.split("\t", -1);
            if (f.length != 7 || f[0].isEmpty() || !mapped(f[1]) || !mapped(f[3])
                    || !strand(f[5]) || !strand(f[6]))
                throw new IOException("Invalid mapped seven-column contact on line " + lineNumber);
            long pos1 = position(f[2], lineNumber);
            long pos2 = position(f[4], lineNumber);
            long[] first = counts.computeIfAbsent(f[1], key -> new long[4]);
            if (f[1].equals(f[3])) {
                first[0] = Math.incrementExact(first[0]);
                if (binSize > 0 && (pos1 - 1) / binSize == (pos2 - 1) / binSize)
                    first[3] = Math.incrementExact(first[3]);
            } else {
                long[] second = counts.computeIfAbsent(f[3], key -> new long[4]);
                first[1] = Math.incrementExact(first[1]);
                second[2] = Math.incrementExact(second[2]);
            }
        }
        if (counts.isEmpty()) throw new IOException("The input contains no mapped contacts");
        var result = new LinkedHashMap<String, Counts>();
        counts.forEach((chrom, n) -> result.put(chrom, new Counts(n[0], n[1], n[2], binSize == 0 ? -1 : n[3])));
        return result;
    }

    private static boolean mapped(String chromosome) {
        if (chromosome.isEmpty() || chromosome.equals("!") || chromosome.equals(".")) return false;
        for (int i = 0; i < chromosome.length(); i++)
            if (Character.isWhitespace(chromosome.charAt(i)) || Character.isISOControl(chromosome.charAt(i))) return false;
        return true;
    }

    private static long position(String value, long lineNumber) throws IOException {
        if (!value.isEmpty() && value.charAt(0) >= '1' && value.charAt(0) <= '9') {
            try {
                // parseLong accepts Unicode digits; the projected pairs format uses ASCII.
                for (int i = 1; i < value.length(); i++)
                    if (value.charAt(i) < '0' || value.charAt(i) > '9') throw new NumberFormatException();
                return Long.parseLong(value);
            } catch (NumberFormatException ignored) { }
        }
        throw new IOException("Invalid one-based coordinate on line " + lineNumber);
    }

    private static boolean strand(String value) { return value.equals("+") || value.equals("-"); }
}
