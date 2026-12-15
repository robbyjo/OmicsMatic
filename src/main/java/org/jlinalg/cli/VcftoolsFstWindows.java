/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.util.HashSet;
import java.util.Set;
import java.util.TreeMap;

/** Accumulate overlapping WC84 estimates while retaining only still-open windows. */
final class VcftoolsFstWindows {
    private final VcftoolsWindows geometry;
    private final int minSites;
    private final TreeMap<Long, Bin> open = new TreeMap<>();
    private final Set<String> chromosomes = new HashSet<>();
    private String chromosome;
    private int lastPosition;
    private long rowsWritten;
    private long windowsBelowMinimum;

    VcftoolsFstWindows(VcftoolsWindows geometry, int minSites) {
        this.geometry = geometry;
        this.minSites = minSites;
    }

    void observe(BufferedWriter writer, String chrom, int position, double between, double total) throws IOException {
        if (!chrom.equals(chromosome)) {
            if (!chromosomes.add(chrom)) throw new IOException("Group VCF records by chromosome for fst-windows: " + chrom);
            finish(writer);
            chromosome = chrom;
            lastPosition = 0;
        }
        if (position < lastPosition) throw new IOException("Sort VCF positions within chromosome " + chrom);
        lastPosition = position;
        long first = geometry.firstIndex(position);
        while (!open.isEmpty() && open.firstKey() < first) writeFirst(writer);
        double ratio = between / total;
        if (Double.isNaN(ratio)) return;
        long last = geometry.lastIndex(position);
        for (long index = first; index <= last; index++) {
            Bin bin = open.computeIfAbsent(index, key -> new Bin());
            bin.between += between;
            bin.total += total;
            bin.ratios += ratio;
            bin.count++;
        }
    }

    void finish(BufferedWriter writer) throws IOException {
        while (!open.isEmpty()) writeFirst(writer);
    }

    long rowsWritten() { return rowsWritten; }
    long windowsBelowMinimum() { return windowsBelowMinimum; }

    private void writeFirst(BufferedWriter writer) throws IOException {
        var entry = open.pollFirstEntry();
        long index = entry.getKey();
        Bin bin = entry.getValue();
        if (bin.count < minSites) {
            windowsBelowMinimum++;
            return;
        }
        if (bin.total == 0 || Double.isNaN(bin.between) || Double.isNaN(bin.total)) return;
        writer.write(chromosome + "\t" + geometry.start(index) + "\t" + geometry.end(index) + "\t" + bin.count
                + "\t" + bin.between / bin.total + "\t" + bin.ratios / bin.count + "\n");
        rowsWritten++;
    }

    private static final class Bin {
        long count;
        double between;
        double total;
        double ratios;
    }
}
