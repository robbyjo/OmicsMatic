/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** One chromosome of a SNP-major PLINK panel, using A2 dosages as in Popcorn. */
final class PopcornPanel implements Closeable {
    record Site(int index, int bp, String id, String a1, String a2, double weight) { }
    final List<Site> sites = new ArrayList<>();
    final int samples;
    final int chromosome;
    private final RandomAccessFile bed;
    private final byte[] row;

    PopcornPanel(Path prefix, boolean weighted) throws IOException {
        Set<String> ids = new HashSet<>();
        try (var fam = Files.newBufferedReader(Path.of(prefix + ".fam"))) {
            for (String line; (line = fam.readLine()) != null;) {
                String[] f = line.strip().split("\\s+");
                check(f.length == 6 && ids.add(f[0] + "\t" + f[1]), "Require six FAM columns and distinct FID/IID pairs");
            }
        }
        samples = ids.size();
        check(samples >= 3 && samples <= 1_000_000, "Require 3 to 1,000,000 samples per reference panel");
        ids.clear();
        int chr = 0, bp = 0;
        try (var bim = Files.newBufferedReader(Path.of(prefix + ".bim"));
             var weights = weighted ? Files.newBufferedReader(Path.of(prefix + ".h2weight")) : null) {
            for (String line; (line = bim.readLine()) != null;) {
                String[] f = line.split("\t", -1);
                check(f.length == 6 && Arrays.stream(f).noneMatch(String::isBlank), "Require six tab-delimited BIM columns");
                int c = Integer.parseInt(f[0]), pos = Integer.parseInt(f[3]);
                check(c > 0 && (chr == 0 || chr == c) && pos > bp, "Require one numeric chromosome with strictly increasing positive BP");
                check(Double.isFinite(Double.parseDouble(f[2])), "Invalid genetic position");
                check(!f[1].matches(".*\\s.*") && !f[1].equals("NA") && ids.add(f[1]), "Missing, malformed or repeated BIM identifier " + f[1]);
                chr = c;
                bp = pos;
                double w = 1;
                if (weighted) {
                    String next = weights.readLine();
                    check(next != null, "Missing h2weight row for " + f[1]);
                    String[] pair = next.split("\t", -1);
                    check(pair.length == 2 && f[1].equals(pair[0]), "BIM and h2weight IDs must agree in order");
                    if (Set.of("", "NA", "NaN", "nan", "N/A").contains(pair[1])) w = Double.NaN;
                    else {
                        w = Double.parseDouble(pair[1]);
                        check(Double.isFinite(w) && w >= 0, "Invalid h2weight for " + f[1]);
                    }
                }
                sites.add(new Site(sites.size(), bp, f[1], f[4], f[5], w));
            }
            check(!weighted || weights.readLine() == null, "Extra h2weight rows");
        }
        check(sites.size() >= 2, "Need at least two variants in each panel");
        chromosome = chr;
        row = new byte[(samples + 3) / 4];
        bed = new RandomAccessFile(prefix + ".bed", "r");
        try {
            check(bed.length() == 3L + (long)row.length * sites.size(), "BED size does not match BIM and FAM");
            check(bed.read() == 0x6c && bed.read() == 0x1b && bed.read() == 1, "Require SNP-major PLINK BED");
        } catch (IOException ex) {
            bed.close();
            throw ex;
        }
    }

    // The source frequency pass excludes its final index even if to_bp falls between SNPs.
    int rangeEnd(Integer to) {
        int end = sites.size();
        if (to == null) return end;
        while (end > 0 && sites.get(end - 1).bp() > to) end--;
        return end - 1;
    }

    Calls read(Site site) throws IOException {
        long offset = 3L + (long)row.length * site.index();
        if (bed.getFilePointer() != offset) bed.seek(offset);
        bed.readFully(row);
        return new Calls(row, samples);
    }

    @Override public void close() throws IOException { bed.close(); }
    static void check(boolean ok, String message) throws IOException {
        if (!ok) throw new IOException(message);
    }

    /** Bit planes for fast integer dot products. Missing calls contribute zero after centering. */
    static final class Calls {
        private final long[] one, two, missing;
        private final long sum, n, variance;
        final double calledFraction;

        Calls(byte[] raw, int size) {
            int words = (size + 63) / 64;
            one = new long[words];
            two = new long[words];
            missing = new long[words];
            long het = 0, hom = 0, absent = 0;
            for (int i = 0; i < size; i++) {
                int code = (raw[i >>> 2] >>> (2 * (i & 3))) & 3;
                switch (code) {
                    case 1 -> { missing[i >>> 6] |= 1L << i; absent++; }
                    case 2 -> { one[i >>> 6] |= 1L << i; het++; }
                    case 3 -> { two[i >>> 6] |= 1L << i; hom++; }
                    default -> { /* A1 homozygote */ }
                }
            }
            n = size - absent;
            sum = het + 2 * hom;
            variance = n * (het + 4 * hom) - sum * sum;
            calledFraction = (double)n / size;
        }

        double frequency() {
            // Upstream zeroes variance-free columns only when the unmasked variance is finite.
            return variance == 0 && calledFraction == 1 ? 0 : sum / (2.0 * n);
        }

        void requireVariable(String id) throws IOException {
            check(variance > 0, "Zero genotype variance after mean imputation for " + id);
        }

        double correlation(Calls b) {
            long product = 0;
            for (int k = 0; k < one.length; k++) {
                product += Long.bitCount(one[k] & b.one[k])
                        + 2L * Long.bitCount((one[k] & b.two[k]) | (two[k] & b.one[k]))
                        + 4L * Long.bitCount(two[k] & b.two[k]);
            }
            if (calledFraction == 1 && b.calledFraction == 1) {
                return (n * product - sum * b.sum) / Math.sqrt((double)variance * b.variance);
            }
            long sx = sum, sy = b.sum, shared = n;
            for (int k = 0; k < one.length; k++) {
                shared -= Long.bitCount(b.missing[k] & ~missing[k]);
                sx -= Long.bitCount(one[k] & b.missing[k]) + 2L * Long.bitCount(two[k] & b.missing[k]);
                sy -= Long.bitCount(b.one[k] & missing[k]) + 2L * Long.bitCount(b.two[k] & missing[k]);
            }
            // Integer centering keeps exact zeros stable. Each product fits at the sample limit.
            long numerator = (n * product - sum * sy) * b.n - (n * sx - shared * sum) * b.sum;
            return numerator / Math.sqrt((double)n * b.n * variance * b.variance);
        }
    }
}
