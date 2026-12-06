package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.AmpliconArchitectNative.number;
import static org.jlinalg.cli.AmpliconArchitectNative.row;

/** A segment can occur multiple times and in either orientation within one reconstruction. */
final class AmpliconArchitectNativeWalks {
    private AmpliconArchitectNativeWalks() {}

    private record Region(String id, String chrom, long start, long end) {
        long length() { return end - start + 1; }
    }
    private record Step(String segment, char strand) {}
    private record Walk(String id, String copies, List<Step> steps) {}

    static void write(Path input, Path products, Map<String,Object> summary, List<String> warnings) throws IOException {
        Map<String,Region> segments = new LinkedHashMap<>();
        List<Region> intervals = new ArrayList<>();
        Map<String,Walk> walks = new LinkedHashMap<>();
        try (BufferedReader reader = FollowupSupport.textReader(input)) {
            int num = 0;
            for (String raw; (raw = reader.readLine()) != null;) {
                String loc = input + ":" + ++num;
                String line = raw.strip();
                if (line.isEmpty() || line.startsWith("#") || line.equalsIgnoreCase("List of cycle segments")) continue;
                if (line.startsWith("Cycle=")) {
                    Walk w = walk(line, loc);
                    if (walks.putIfAbsent(w.id, w) != null) throw new IOException("Duplicate walk " + w.id + " at " + loc);
                } else {
                    String[] f = line.split("\\s+");
                    if (f.length < 5 || !(f[0].equals("Interval") || f[0].equals("Segment")))
                        throw new IOException("Expected an AA Interval, Segment or Cycle at " + loc);
                    long start = number(f[3], loc), end = number(f[4], loc);
                    if (start < 0 || end < start || end == Long.MAX_VALUE) throw new IOException("Invalid inclusive interval at " + loc);
                    Region r = new Region(f[1],f[2],start,end);
                    if (f[0].equals("Interval")) intervals.add(r);
                    else if (r.id.equals("0") || segments.putIfAbsent(r.id,r) != null)
                        throw new IOException("Invalid or duplicate genomic segment " + r.id + " at " + loc);
                }
            }
        }
        if (intervals.isEmpty() && segments.isEmpty() && walks.isEmpty()) throw new IOException("No AA cycle-file records in " + input);
        writeRegions(products.resolve("segments.tsv"),"segment_id",segments.values());
        writeRegions(products.resolve("intervals.tsv"),"interval_id",intervals);
        int open = 0;
        try (BufferedWriter ws = Files.newBufferedWriter(products.resolve("walks.tsv"));
             BufferedWriter ss = Files.newBufferedWriter(products.resolve("walk-steps.tsv"))) {
            ws.write("walk_id\tcopy_count\ttopology\tsteps\tgenomic_steps\tdistinct_segments\tlength_bp\n");
            ss.write("walk_id\tstep\tsegment_id\tstrand\tchrom\tentry_pos\texit_pos\tinclusive_bases\n");
            for (Walk w : walks.values()) {
                Set<String> distinct = new HashSet<>();
                int index = 0, sentinels = 0;
                long bases = 0;
                for (Step step : w.steps) {
                    index++;
                    if (step.segment.equals("0")) {
                        sentinels++;
                        row(ss,w.id,index,"0",step.strand,"","","",0);
                    } else {
                        Region r = segments.get(step.segment);
                        if (r == null) throw new IOException("Walk " + w.id + " references undefined segment " + step.segment + " in " + input);
                        boolean reverse = step.strand == '-';
                        row(ss,w.id,index,r.id,step.strand,r.chrom,reverse ? r.end : r.start,reverse ? r.start : r.end,r.length());
                        bases = Math.addExact(bases,r.length());
                        distinct.add(r.id);
                    }
                }
                if (sentinels > 0) {
                    open++;
                    if (sentinels != 2) warnings.add("Walk " + w.id + " has " + sentinels + " source steps. Inspect their positions in walk-steps.tsv.");
                }
                row(ws,w.id,w.copies,sentinels == 0 ? "closed" : "open",index,index - sentinels,distinct.size(),bases);
            }
        }
        summary.put("intervals",intervals.size());
        summary.put("TotalIntervalSize",intervals.stream().mapToLong(Region::length).sum());
        summary.put("segments",segments.size());
        summary.put("walks",walks.size());
        summary.put("open_walks",open);
        summary.put("closed_walks",walks.size() - open);
    }

    private static void writeRegions(Path destination, String idLabel, Iterable<Region> records) throws IOException {
        try (BufferedWriter w = Files.newBufferedWriter(destination)) {
            row(w,idLabel,"chrom","start","end","inclusive_bases");
            for (Region r : records) row(w,r.id,r.chrom,r.start,r.end,r.length());
        }
    }

    private static Walk walk(String line, String loc) throws IOException {
        String[] fields = line.split(";", -1);
        Map<String,String> values = new LinkedHashMap<>();
        for (String field : fields) {
            int eq = field.indexOf('=');
            if (eq < 1 || values.putIfAbsent(field.substring(0,eq),field.substring(eq+1)) != null)
                throw new IOException("Invalid cycle fields at " + loc);
        }
        String id = values.getOrDefault("Cycle","");
        String copies = values.getOrDefault("Copy_count","");
        String steps = values.getOrDefault("Segments","");
        if (id.isEmpty() || steps.isEmpty()) throw new IOException("Empty cycle ID or segment list at " + loc);
        AmpliconArchitectNative.finite(copies,loc);
        List<Step> parsed = new ArrayList<>();
        for (String s : steps.split(",",-1)) {
            if (s.length() < 2 || !(s.endsWith("+") || s.endsWith("-")))
                throw new IOException("Invalid signed segment " + s + " at " + loc);
            parsed.add(new Step(s.substring(0,s.length()-1),s.charAt(s.length()-1)));
        }
        return new Walk(id,copies,parsed);
    }
}
