/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMProgramRecord;
import htsjdk.samtools.util.Interval;
import htsjdk.samtools.util.IntervalList;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import java.util.Locale;
import java.util.Map;

/** WARP ScatterIntervalList's genome-ordered Picard balancing-with-overflow partition. */
final class WarpExomeNativeScatter {
    private WarpExomeNativeScatter() {}

    private record Shard(String directory, int begin, int end, long bases) {}

    static Map<String,Object> write(Map<String,String> options, Path products) throws IOException {
        int count = integer(options,"scatter-count"), band = integer(options,"break-bands");
        if (count < 2) {
            throw new IOException("Use --scatter-count of 2 or more. At count 1 Picard expects a file but the WARP WDL supplies the out directory.");
        }
        if (band < 0) throw new IOException("--break-bands must be zero or a positive band width.");
        var input = IntervalList.fromPath(WarpExomeNative.input(options, "intervals"));
        var normalized = input.sorted().uniqued();
        List<Interval> intervals = normalized.getIntervals();
        if (band > 0) intervals = IntervalList.breakIntervalsAtBandMultiples(intervals, band);
        long total = 0;
        int widest = 0;
        for (Interval interval : intervals) {
            total += interval.length();
            widest = Math.max(widest,interval.length());
        }
        // Source maintains the widest block and will never split it to fill an underweight shard.
        long ideal = Math.max(widest,Math.max(1,(int) (total / count)));
        List<Shard> parts = split(intervals,count,total,ideal);
        // WDL renames the output files in lexical glob order, which can differ from their numeric index above 9999.
        parts.sort(Comparator.comparing(Shard::directory));
        SAMFileHeader header = input.getHeader().clone();
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        int id = 1;
        while (header.getProgramRecord(Integer.toString(id)) != null) id++;
        var pg = new SAMProgramRecord(Integer.toString(id));
        pg.setProgramName("OmicsMatic-WARP-Scatter");
        pg.setCommandLine("warp-exome scatter --scatter-count " + count + " --break-bands " + band);
        header.addProgramRecord(pg);
        Path root = Files.createDirectory(products.resolve("out"));
        try (BufferedWriter table = Files.newBufferedWriter(products.resolve("scatter.tsv"))) {
            table.write("shard\tpath\tintervals\tbases\n");
            for (int i = 0; i < parts.size(); i++) {
                Shard shard = parts.get(i);
                var list = new IntervalList(header);
                for (int j = shard.begin; j < shard.end; j++) list.add(intervals.get(j));
                String name = (i + 1) + "scattered.interval_list";
                list.write(Files.createDirectory(root.resolve(shard.directory)).resolve(name));
                table.write((i + 1) + "\tout/" + shard.directory + "/" + name + "\t"
                        + (shard.end - shard.begin) + "\t" + shard.bases + "\n");
            }
        }
        List<String> warnings = parts.size() == count ? List.of() : List.of("Requested " + count + " shards, emitted "
                + parts.size() + ". The original WARP/Picard mode keeps intervals whole after band splitting.");
        return Map.of("requested_shards",count,"interval_count",parts.size(),"input_rows",input.getIntervals().size(),
                "normalized_interval_rows",intervals.size(),"unique_bases",total,"warnings",warnings);
    }

    private static List<Shard> split(List<Interval> intervals,int count,long remaining,long ideal) {
        List<Shard> parts = new ArrayList<>();
        int begin = 0;
        while (begin < intervals.size()) {
            int number = parts.size() + 1;
            int end = begin;
            long bases = 0;
            while (end < intervals.size()) {
                long proposed = bases + intervals.get(end).length();
                // Picard includes a potential overflow if the *other* shards would otherwise exceed the ideal.
                if (number < count && proposed > ideal && (remaining - bases) / (double) (count - number) <= ideal) break;
                bases = proposed;
                end++;
            }
            if (end == begin) throw new IllegalStateException("Empty split in WARP interval scatter");
            parts.add(new Shard(String.format(Locale.ROOT,"temp_%04d_of_%d",number,count),begin,end,bases));
            remaining -= bases;
            begin = end;
        }
        return parts;
    }

    private static int integer(Map<String,String> options,String key) throws IOException {
        String value = FollowupSupport.required(options,key);
        try { return Integer.parseInt(value); }
        catch (NumberFormatException ex) { throw new IOException("--" + key + " requires an integer, got " + value,ex); }
    }
}
