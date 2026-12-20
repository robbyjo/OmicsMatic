/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** Union of measured capture intervals. BED coordinates are zero-based and half-open. */
final class ExomeTargets {
    private final Map<String, NavigableMap<Long, Long>> ranges;
    private final long bases;

    private ExomeTargets(Map<String, NavigableMap<Long, Long>> ranges, long bases) {
        this.ranges = ranges;
        this.bases = bases;
    }

    long bases() { return bases; }

    /** Test the one-based VCF anchor, keeping contig names literal. */
    boolean contains(String chrom, long position) {
        var contig = ranges.get(chrom);
        if (contig == null || position <= 0) return false;
        long offset = position - 1;
        var range = contig.floorEntry(offset);
        return range != null && offset < range.getValue();
    }

    static ExomeTargets read(Path bed) throws IOException {
        var ranges = new HashMap<String, NavigableMap<Long, Long>>();
        try (var in = reader(bed)) {
            long line = 0;
            for (String text; (text = in.readLine()) != null;) {
                line++;
                if (text.isBlank() || text.startsWith("#")) continue;
                String[] f = text.split("\t", 4);
                if (f.length < 3 || f[0].isEmpty() || f[0].codePoints().anyMatch(
                        c -> Character.isWhitespace(c) || Character.isSpaceChar(c) || Character.isISOControl(c)))
                    throw new IOException("BED line " + line + " needs a contig, start and end separated by tabs");
                long start = coordinate(f[1], line);
                long end = coordinate(f[2], line);
                if (end <= start) throw new IOException("BED line " + line + " requires end > start");
                merge(ranges.computeIfAbsent(f[0], k -> new TreeMap<>()), start, end);
            }
        }
        if (ranges.isEmpty()) throw new IOException("Supply at least one captured and sequenced BED interval");
        long count = 0;
        for (var contig : ranges.values()) {
            for (var range : contig.entrySet()) {
                long length = range.getValue() - range.getKey();
                if (length > Long.MAX_VALUE - count) throw new IOException("BED union exceeds 64-bit base count");
                count += length;
            }
        }
        return new ExomeTargets(ranges, count);
    }

    private static long coordinate(String value, long line) throws IOException {
        if (!value.isEmpty() && value.chars().allMatch(c -> c >= '0' && c <= '9')) {
            try { return Long.parseLong(value); }
            catch (NumberFormatException overflow) { /* Keep the submitted text out of diagnostics. */ }
        }
        throw new IOException("BED line " + line + " requires nonnegative 64-bit integer coordinates");
    }

    private static void merge(NavigableMap<Long, Long> contig, long start, long end) {
        var left = contig.floorEntry(start);
        if (left != null && left.getValue() >= start) {
            start = left.getKey();
            end = Math.max(end, left.getValue());
            contig.remove(start);
        }
        for (var next = contig.ceilingEntry(start); next != null && next.getKey() <= end;
                next = contig.ceilingEntry(start)) {
            end = Math.max(end, next.getValue());
            contig.remove(next.getKey());
        }
        contig.put(start, end);
    }

    /** Read plain UTF-8 or gzip (including concatenated members), regardless of the filename. */
    static BufferedReader reader(Path path) throws IOException {
        var raw = new BufferedInputStream(Files.newInputStream(path));
        try {
            raw.mark(2);
            boolean compressed = raw.read() == 0x1f && raw.read() == 0x8b;
            raw.reset();
            InputStream data = compressed ? new GZIPInputStream(raw, 65536) : raw;
            return new BufferedReader(new InputStreamReader(data, StandardCharsets.UTF_8.newDecoder()));
        } catch (IOException e) {
            raw.close();
            throw e;
        }
    }
}
