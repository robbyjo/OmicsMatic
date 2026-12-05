/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.util.*;

/** Per-cell state. PCR multiplicities affect the duplicate fraction only. */
final class SnapAtac2NativeCell {
    private final SnapAtac2NativeGenome genome;
    private final int bin;
    private final long[] profile = new long[4001];
    private final Map<Long,Integer> siteDepth = new HashMap<>();
    private final TreeMap<Long,Long> tileCounts = new TreeMap<>(), sizes = new TreeMap<>();
    private long chromatin, mitochondrial, multiplicity;
    boolean zeroTotal, wrapped;

    SnapAtac2NativeCell(SnapAtac2NativeGenome genome, int bin) { this.genome = genome; this.bin = bin; }

    void add(SnapAtac2Native.Fragment f) {
        var chrom = genome.chromosomes.get(f.chrom());
        if (chrom.mitochondrial) mitochondrial++;
        else chromatin++;
        multiplicity += f.count();
        if (f.strand() == 0) sizes.merge(f.end() - f.start(), 1L, Long::sum);
        if (f.strand() >= 0) insert(chrom, f.start());
        if (f.strand() <= 0) insert(chrom, f.end() - 1);
    }

    private void insert(SnapAtac2NativeGenome.Chromosome chrom, long position) {
        if (!chrom.mitochondrial) chrom.countPromoters(position, profile);
        if (bin == 0 || chrom.firstTile < 0 || position >= chrom.length) return;
        long site = chrom.baseOffset + position;
        int count = siteDepth.getOrDefault(site, 0);
        siteDepth.put(site, (count + 1) & 255);
        if (count == 255) wrapped = true;
        tileCounts.merge(chrom.firstTile + position / bin, count == 255 ? -255L : 1L, Long::sum);
    }

    static double enrichment(long[] profile) {
        long background = 0, window = 0;
        for (int i = 0; i < 100; i++) background += profile[i] + profile[i + 3901];
        for (int i = 0; i < 6; i++) window += profile[i];
        double max = 0;
        for (int i = 0; i < profile.length; i++) {
            int left = Math.max(0, i - 5), right = Math.min(profile.length, i + 6);
            max = Math.max(max, (double) window / (right - left));
            if (i >= 5) window -= profile[left];
            if (right < profile.length) window += profile[right];
        }
        return max / (background / 200.0 + 0.1);
    }

    void emit(String barcode, long minFragments, double minTsse, String rule, BufferedWriter qc,
              BufferedWriter lengths, SnapAtac2NativeTiles tiles) throws IOException {
        double tsse = enrichment(profile);
        boolean keep = rule.equals("either-pass") ? chromatin >= minFragments || tsse >= minTsse :
                chromatin >= minFragments && tsse >= minTsse;
        long rows = chromatin + mitochondrial;
        zeroTotal |= multiplicity == 0;
        double duplicate = 1.0 - (double) rows / multiplicity, mito = (double) mitochondrial / rows;
        qc.write(barcode + "\t" + chromatin + "\t" + tsse + "\t" + duplicate + "\t" + mito + "\t" + keep + "\n");
        for (var entry : sizes.entrySet()) lengths.write(barcode + "\t" + entry.getKey() + "\t" + entry.getValue() + "\n");
        if (keep) tiles.accept(barcode, tileCounts);
    }

    void clear() {
        Arrays.fill(profile, 0);
        chromatin = mitochondrial = multiplicity = 0;
        siteDepth.clear(); tileCounts.clear(); sizes.clear();
    }
}
