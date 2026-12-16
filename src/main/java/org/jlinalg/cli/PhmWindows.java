/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.apache.commons.csv.*;

/** Sweep a coordinate-sorted variant table across overlapping autosomal cis windows. */
final class PhmWindows<T> {
    record Point<T>(int chrom, int pos, T value) {}
    @FunctionalInterface interface Decoder<T> { T read(CSVRecord row) throws IOException; }

    private final Iterator<CSVRecord> rows;
    private final Decoder<T> decoder;
    private final ArrayDeque<Point<T>> window = new ArrayDeque<>();
    private CSVRecord next;
    private int chr, pos;

    PhmWindows(CSVParser input, Decoder<T> decoder) throws IOException {
        this.rows = input.iterator();
        this.decoder = decoder;
        advance();
    }

    private void advance() throws IOException {
        next = null;
        while (rows.hasNext()) {
            CSVRecord row = rows.next();
            int c = PhmTables.chrom(PhmTables.field(row, "chrom"));
            if (c == 0) continue;
            int p = PhmTables.positive(PhmTables.field(row, "pos"), "pos");
            if (c < chr || (c == chr && p < pos)) throw new IOException("Sort input by numeric chromosome and position before running PHM");
            next = row;
            chr = c;
            pos = p;
            break;
        }
    }

    Collection<Point<T>> at(PhmTables.Locus site, int width) throws IOException {
        long low = Math.max(1L, (long)site.tss() - width);
        long high = (long)site.tss() + width;
        while (!window.isEmpty() && (window.peekFirst().chrom() < site.chrom() || window.peekFirst().pos() < low)) window.removeFirst();
        while (next != null && (chr < site.chrom() || chr == site.chrom() && pos <= high)) {
            if (chr == site.chrom() && pos >= low) window.addLast(new Point<>(chr, pos, decoder.read(next)));
            advance();
        }
        return window;
    }
}
