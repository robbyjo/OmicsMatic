/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.tribble.readers.TabixReader;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Three-way indexed sweep. A site means an exact CHROM and POS, independent of END and REF. */
final class RtgMergeSites {
    private RtgMergeSites() {}
    record Summary(long sites, long shared, long collapsedSites, long collapsedRecords,
                   long first, long second, long merged) {}

    private static final class Cursor {
        private final TabixReader.Iterator iterator;
        private final String chrom;
        private int pos;
        Cursor(TabixReader reader, String chrom) throws IOException {
            this.chrom = chrom;
            int id = reader.chr2tid(chrom);
            iterator = id < 0 ? null : reader.query(id, 0, 1 << 29);
            advance();
        }
        private void advance() throws IOException {
            String line = iterator == null ? null : iterator.next();
            if (line == null) { pos = Integer.MAX_VALUE; return; }
            int tab = line.indexOf('\t'), next = line.indexOf('\t', tab + 1);
            if (tab < 1 || next <= tab + 1 || !line.substring(0, tab).equals(chrom))
                throw new IOException("Invalid record from the tabix index. Recheck contigs.");
            int value = Integer.parseInt(line, tab + 1, next, 10);
            if (value < pos || value < 1 || value > (1 << 29))
                throw new IOException("Expected sorted positive VCF positions within TBI range.");
            pos = value;
        }
        long take(int position) throws IOException {
            long count = 0;
            while (pos == position) { count++; advance(); }
            return count;
        }
    }

    /** Use an index query per contig so input contig orders can differ. No per-variant collection. */
    static Summary check(Path first, Path second, Path merged, Path output) throws IOException {
        try (var a = new TabixReader(first.toString());
             var b = new TabixReader(second.toString());
             var m = new TabixReader(merged.toString());
             var writer = Files.newBufferedWriter(output, StandardOpenOption.CREATE_NEW)) {
            Set<String> names = new TreeSet<>(m.getChromosomes());
            names.addAll(a.getChromosomes());
            names.addAll(b.getChromosomes());
            writer.write("chrom\tpos\tfirst_records\tsecond_records\tmerged_records\tcollapsed_records\n");
            Tally totals = new Tally();
            for (String chrom : names) {
                Cursor x = new Cursor(a, chrom), y = new Cursor(b, chrom), z = new Cursor(m, chrom);
                while (true) {
                    int pos = Math.min(Math.min(x.pos, y.pos), z.pos);
                    if (pos == Integer.MAX_VALUE) break;
                    long na = x.take(pos), nb = y.take(pos), nm = z.take(pos);
                    totals.add(writer, chrom, pos, na, nb, nm);
                }
            }
            return totals.summary();
        }
    }

    static final class Tally {
        private long sites, shared, collapsedSites, collapsedRecords, first, second, merged;
        Summary summary() {
            return new Summary(sites, shared, collapsedSites, collapsedRecords, first, second, merged);
        }

        void add(Writer writer, String chrom, int position, long a, long b, long m) throws IOException {
            long collapsed = a + b - m;
            if (m == 0 || collapsed < 0)
                throw new IOException("Unexpected RTG position loss or gain. Check the input contigs and rtg.log.");
            sites++;
            if (a > 0 && b > 0) shared++;
            if (collapsed > 0) collapsedSites++;
            collapsedRecords += collapsed;
            first += a;
            second += b;
            merged += m;
            if (a + b > 1) writer.write(chrom + "\t" + position + "\t" + a + "\t" + b + "\t" + m
                    + "\t" + collapsed + "\n");
        }
    }
}
