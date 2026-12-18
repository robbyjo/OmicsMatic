/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** Matched BED windows for the retrospective P013 comparison, without extracting sequences. */
final class ChipPeakPairs {
    private ChipPeakPairs() {}

    private static final int HALF = 100;
    private static final int SHIFT = 1000;

    /** Both BEDs share the original one-based data row ordinal, even for unnamed or repeated peaks. */
    static long select(Path peaks, Path sizes, Path blacklist, Path out) throws IOException {
        Map<String, Long> lengths = new HashMap<>();
        read(sizes, f -> {
            if (f.length != 2) throw new IllegalArgumentException("Expected chromosome and size");
            long n = Long.parseLong(f[1]);
            if (n <= 0 || lengths.putIfAbsent(f[0], n) != null)
                throw new IllegalArgumentException("Nonpositive size or duplicate chromosome " + f[0]);
        });
        if (lengths.isEmpty()) throw new IOException("No chromosome sizes in " + sizes);
        var mask = blacklistIndex(blacklist, lengths);
        var created = new ArrayList<Path>();
        var counts = new Counts();
        try (var foreground = output(out, "foreground.bed", created);
             var background = output(out, "background.bed", created);
             var audit = output(out, "pairs.tsv", created);
             var totals = output(out, "counts.tsv", created)) {
            audit.write("pair_id\tchrom\tsummit\tstatus\n");
            read(peaks, f -> {
                if (f.length != 10) throw new IllegalArgumentException("Expected 10 narrowPeak fields");
                String chrom = f[0];
                long start = Long.parseLong(f[1]), end = Long.parseLong(f[2]), offset = Long.parseLong(f[9]);
                if (start < 0 || end <= start || offset < 0 || offset >= end - start)
                    throw new IllegalArgumentException("Invalid narrowPeak interval or missing/out-of-range summit offset");
                long summit = start + offset;
                String id = "p" + ++counts.input;
                String status;
                // Check by subtraction before adding HALF. A missing chromosome has no valid window.
                if (summit < SHIFT + HALF || summit > lengths.getOrDefault(chrom, 0L) - HALF) {
                    status = "BOUNDS";
                    counts.bounds++;
                } else if (overlaps(mask.get(chrom), summit) || overlaps(mask.get(chrom), summit - SHIFT)) {
                    status = "BLACKLIST";
                    counts.blacklisted++;
                } else {
                    status = "RETAINED";
                    counts.retained++;
                    writeBed(foreground, chrom, summit, id);
                    writeBed(background, chrom, summit - SHIFT, id);
                }
                audit.write(id + "\t" + chrom + "\t" + summit + "\t" + status + "\n");
            });
            if (counts.input == 0) throw new IOException("No narrowPeak records in " + peaks);
            totals.write("input_peaks\tbounds_exclusions\tblacklist_pair_exclusions\tretained_pairs\n");
            totals.write(counts.input + "\t" + counts.bounds + "\t" + counts.blacklisted + "\t" + counts.retained + "\n");
        } catch (IOException | RuntimeException failure) {
            for (Path path : created) {
                try { Files.deleteIfExists(path); }
                catch (IOException cleanup) { failure.addSuppressed(cleanup); }
            }
            throw failure;
        }
        return counts.retained;
    }

    private static final class Counts {
        long input, bounds, blacklisted, retained;
    }

    // Index the furthest end at or before each start, including nested and duplicate intervals.
    private static Map<String, NavigableMap<Long, Long>> blacklistIndex(Path blacklist, Map<String, Long> sizes)
            throws IOException {
        Map<String, NavigableMap<Long, Long>> mask = new HashMap<>();
        read(blacklist, f -> {
            if (f.length < 3) throw new IllegalArgumentException("Expected at least 3 BED fields");
            long start = Long.parseLong(f[1]), end = Long.parseLong(f[2]);
            if (start < 0 || end <= start || end > sizes.getOrDefault(f[0], 0L))
                throw new IllegalArgumentException("Invalid or out-of-bounds blacklist interval on " + f[0]);
            mask.computeIfAbsent(f[0], k -> new TreeMap<>()).merge(start, end, Math::max);
        });
        for (var intervals : mask.values()) {
            long last = 0;
            for (var entry : intervals.entrySet()) {
                last = Math.max(last, entry.getValue());
                entry.setValue(last);
            }
        }
        return mask;
    }

    private static boolean overlaps(NavigableMap<Long, Long> mask, long center) {
        if (mask == null) return false;
        var interval = mask.lowerEntry(center + HALF);
        return interval != null && interval.getValue() > center - HALF;
    }

    private static void writeBed(Writer out, String chrom, long center, String id) throws IOException {
        out.write(chrom + "\t" + (center - HALF) + "\t" + (center + HALF) + "\t" + id + "\n");
    }

    private static BufferedWriter output(Path out, String name, List<Path> created) throws IOException {
        Path path = out.resolve(name);
        var writer = Files.newBufferedWriter(path, StandardOpenOption.CREATE_NEW);
        created.add(path);
        return writer;
    }

    @FunctionalInterface
    private interface Row {
        void accept(String[] fields) throws IOException;
    }

    private static void read(Path path, Row row) throws IOException {
        try (var raw = new BufferedInputStream(Files.newInputStream(path))) {
            raw.mark(2);
            boolean gzip = raw.read() == 0x1f && raw.read() == 0x8b;
            raw.reset();
            try (var reader = new BufferedReader(new InputStreamReader(
                    gzip ? new GZIPInputStream(raw) : raw, StandardCharsets.UTF_8.newDecoder()))) {
                long number = 0;
                String line;
                while ((line = reader.readLine()) != null) {
                    number++;
                    line = line.strip();
                    if (line.isEmpty() || line.startsWith("#") || line.startsWith("track ") ||
                            line.startsWith("browser ")) continue;
                    try { row.accept(line.split("\\s+")); }
                    catch (IllegalArgumentException e) {
                        throw new IOException(path + ":" + number + ": " + e.getMessage(), e);
                    }
                }
            }
        }
    }
}
