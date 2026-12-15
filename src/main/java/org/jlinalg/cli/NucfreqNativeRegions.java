/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.SamReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;

/** NucPlot uses 0-based, end-exclusive intervals, including its contig:start-end syntax. */
final class NucfreqNativeRegions {
    record Region(String contig, int start, int end) { }
    private static final Pattern REGION = Pattern.compile("(.+):(\\d+)-(\\d+)");
    private NucfreqNativeRegions() { }

    static List<Region> select(SamReader bam, String regions, Path bed, boolean all, List<String> warnings)
            throws IOException {
        var dictionary = bam.getFileHeader().getSequenceDictionary();
        List<Region> selected = new ArrayList<>();
        if (regions != null) {
            for (String argument : regions.split(",", -1)) {
                var match = REGION.matcher(argument.strip());
                if (!match.matches()) throw new IOException("Supply --regions as contig:start-end, separated by commas (0-based, end-exclusive)");
                add(selected,dictionary,match.group(1),match.group(2),match.group(3),warnings);
            }
        }
        if (bed != null) {
            try (var rows = GwasE2gTsv.open(bed)) {
                long number = 0;
                for (String line; (line = rows.readLine()) != null;) {
                    number++;
                    if (line.startsWith("#") || line.isBlank()) continue;
                    String[] fields = line.strip().split("\\s+", 4);
                    if (fields.length < 3) throw new IOException("BED line " + number + " needs contig, start and end");
                    add(selected,dictionary,fields[0],fields[1],fields[2],warnings);
                }
            }
        }
        if (regions == null && bed == null) {
            Map<String,int[]> limits = new LinkedHashMap<>();
            try (var records = bam.iterator()) {
                while (records.hasNext()) {
                    var read = records.next();
                    if (read.getAlignmentStart() < 1 || read.getCigar().isEmpty()
                            || read.getReferenceIndex() == null || read.getReferenceIndex() < 0)
                        throw new IOException("Whole-BAM range inference requires a placed alignment and CIGAR for every record. Supply --regions or --bed when the BAM contains unplaced records.");
                    int[] bounds = limits.computeIfAbsent(read.getReferenceName(), k -> new int[]{Integer.MAX_VALUE,0});
                    bounds[0] = Math.min(bounds[0],read.getAlignmentStart() - 1);
                    bounds[1] = Math.max(bounds[1],read.getAlignmentEnd());
                }
            }
            for (var entry : limits.entrySet()) {
                String name = entry.getKey();
                int length = dictionary.getSequence(name).getSequenceLength();
                int start = all ? 0 : entry.getValue()[0];
                int end = all ? length : Math.min(length,entry.getValue()[1]);
                if (start >= end) throw new IOException("No positive-length interval for " + name + "; supply --regions or --bed");
                selected.add(new Region(name,start,end));
            }
            if (all) warnings.add("Full-contig mode uses dictionary lengths for references with alignments. Historical NucPlot -a supplies a 2^31 endpoint that some pysam builds cannot parse.");
        } else if (all) warnings.add("Explicit region coordinates take precedence over --all, as in NucPlot.");
        if (selected.isEmpty()) throw new IOException("No positive-length intervals to count. Supply --regions or a nonempty --bed.");
        return selected;
    }

    private static void add(List<Region> regions, SAMSequenceDictionary dictionary, String name,
                            String from, String to, List<String> warnings) throws IOException {
        var contig = dictionary.getSequence(name);
        if (contig == null) throw new IOException("BAM header contains no reference named " + name);
        long start;
        long end;
        try {
            start = Long.parseLong(from);
            end = Long.parseLong(to);
        } catch (NumberFormatException e) {
            throw new IOException("Expected integer coordinates for reference " + name, e);
        }
        if (end > Integer.MAX_VALUE) throw new IOException("Interval endpoint exceeds the supported BAM coordinate range. Use the actual contig length.");
        long bounded = Math.min(end,contig.getSequenceLength());
        if (start < 0 || start >= bounded)
            throw new IOException("Supply a positive-length 0-based interval within " + name + " (length " + contig.getSequenceLength() + ")");
        if (bounded < end) warnings.add("Clipped requested end " + end + " to BAM reference length " + bounded + " for " + name + ".");
        regions.add(new Region(name,(int) start,(int) bounded));
    }
}
