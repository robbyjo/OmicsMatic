/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.tribble.readers.TabixReader;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.*;

/** The original text-track BinIndexer and ordinary LongRangeTrackConfig paired-anchor format. */
final class WashuContactsBed {
    private WashuContactsBed() {}
    private static final int[] SHIFTS = {26, 23, 20, 17, 14};
    private static final int[] OFFSETS = {1, 9, 73, 585, 4681};
    private static final Pattern MATE = Pattern.compile("([\\w.]+)\\W+(\\d+)\\W+(\\d+)\\W+(\\d+)");
    private static final Pattern FLOAT = Pattern.compile("^[+-]?(?:Infinity|(?:\\d+\\.?\\d*|\\.\\d+)(?:[eE][+-]?\\d+)?)");
    private record Link(int start, int end, String chr2, long start2, long end2, double score) {}

    private static final int LIMIT = 100_000;

    private static Link parse(String[] fields, int start, int end) throws IOException {
        if (fields.length < 4) throw new IOException("Expected a fourth BED field describing the mate anchor");
        var mate = MATE.matcher(fields[3]);
        if (!mate.find()) return null;
        long start2 = Long.parseLong(mate.group(2)), end2 = Long.parseLong(mate.group(3));
        if (end2 < start2) throw new IOException("End before start in linked-BED mate");
        String[] parts = fields[3].split(",", -1);
        var score = FLOAT.matcher(parts.length < 2 ? "" : parts[1].stripLeading());
        double value = score.find() ? Double.parseDouble(score.group()) : Double.NaN;
        return new Link(start, end, mate.group(1), start2, end2, value);
    }

    /** Original util.ensureMaxListLength samples ceil((i / limit) * size) before formatting mates. */
    static long sampledIndex(int i, long size) {
        return size <= LIMIT ? i : (long)Math.ceil((double)i / LIMIT * size);
    }

    static Map<String,Object> indexed(Path bed, Path index, WashuRegion region, Path products) throws IOException {
        long candidates = 0, malformed = 0;
        int start = Math.toIntExact(region.start()), end = Math.toIntExact(region.end());
        try (var tabix = new TabixReader(bed.toString(), index.toString());
             var output = Files.newBufferedWriter(products.resolve("contacts.tsv"))) {
            output.write(WashuContacts.HEADER);
            int tid = tabix.chr2tid(region.chrom());
            var found = tid < 0 ? null : tabix.query(tid, start, end);
            if (found != null) {
                var saved = new ArrayList<String>();
                String line;
                while ((line = found.next()) != null) {
                    if (candidates < LIMIT) saved.add(line);
                    candidates++;
                }
                if (candidates > LIMIT) {
                    saved.clear();
                    found = tabix.query(tid, start, end);
                    long position = 0, next = 0;
                    while ((line = found.next()) != null) {
                        if (position++ == next) {
                            saved.add(line);
                            if (saved.size() == LIMIT) break;
                            next = sampledIndex(saved.size(), candidates);
                        }
                    }
                }
                for (String item : saved) {
                    String[] fields = item.split("\t", -1);
                    Link link = parse(fields, Integer.parseInt(fields[1]), Integer.parseInt(fields[2]));
                    if (link == null) { malformed++; continue; }
                    WashuContacts.row(output, fields[0], link.start(), link.end(), link.chr2(), link.start2(), link.end2(), link.score());
                }
            }
        }
        long sampled = Math.min(candidates, LIMIT);
        var warnings = new ArrayList<String>();
        if (candidates > LIMIT) warnings.add("WashU selected 100000 of " + candidates + " indexed first anchors before formatting the mate field.");
        if (malformed > 0) warnings.add("The original longrange parser skipped " + malformed + " malformed mate fields after indexed selection.");
        return Map.of("input_mode", "WashU remote Tabix data source on local BED and TBI",
                "candidate_rows", candidates, "selected_rows", sampled, "records", sampled - malformed,
                "malformed_mates", malformed, "warnings", warnings);
    }

    private static int bin(int begin, int end) {
        int last = end - 1;
        for (int i = SHIFTS.length - 1; i >= 0; i--) {
            int left = begin >> SHIFTS[i];
            if (left == last >> SHIFTS[i]) return OFFSETS[i] + left;
        }
        return 0;
    }

    static Map<String,Object> run(Path bed, WashuRegion region, Path products) throws IOException {
        if (region.end() > (1L << 29)) throw new IOException("Use the original text index domain below 512 Mb per chromosome");
        var bins = new LinkedHashMap<Integer,List<Link>>();
        bins.put(0, new ArrayList<>());
        for (int i = 0; i < SHIFTS.length; i++) {
            int low = (int)region.start() >> SHIFTS[i], high = (int)(region.end() - 1) >> SHIFTS[i];
            for (int b = low; b <= high; b++) bins.put(OFFSETS[i] + b, new ArrayList<>());
        }
        long malformed = 0, outside = 0, rows = 0;
        try (var input = WashuTracks.reader(bed)) {
            String line;
            long lineNumber = 0;
            while ((line = input.readLine()) != null) {
                lineNumber++;
                if (WashuTracks.header(line)) continue;
                String[] fields = line.split("\t", -1);
                if (!fields[0].equals(region.chrom())) continue;
                if (fields.length < 4) throw new IOException("Expected BED4 on line " + lineNumber);
                int start = Integer.parseInt(fields[1]), end = Integer.parseInt(fields[2]);
                if (start < 0 || end < start || end > (1 << 29)) throw new IOException("Invalid first anchor on line " + lineNumber);
                List<Link> selected = bins.get(bin(start, end));
                if (selected == null) continue;
                Link link = parse(fields, start, end);
                if (link == null) { malformed++; continue; }
                selected.add(link);
                if (end <= region.start() || start >= region.end()) outside++;
                rows++;
            }
        }
        try (var output = Files.newBufferedWriter(products.resolve("contacts.tsv"))) {
            output.write(WashuContacts.HEADER);
            for (var group : bins.values())
                for (Link link : group)
                    WashuContacts.row(output, region.chrom(), link.start(), link.end(), link.chr2(), link.start2(), link.end2(), link.score());
        }
        var warnings = new ArrayList<String>();
        if (malformed > 0) warnings.add("The original longrange parser skipped " + malformed + " malformed mate fields inside the queried index bins.");
        if (outside > 0) warnings.add("The browser text index returned " + outside + " first anchors outside the precise viewport. The table retains these records.");
        return Map.of("input_mode", "WashU ordinary longrange text BED", "records", rows, "malformed_mates", malformed,
                "outside_viewport", outside, "warnings", warnings);
    }
}
