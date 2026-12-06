package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

import static org.jlinalg.cli.AmpliconArchitectNative.number;
import static org.jlinalg.cli.AmpliconArchitectNative.row;

/** Counts supplied half-open repeat records at each native AA endpoint. */
final class AmpliconArchitectNativeOverlap {
    private AmpliconArchitectNativeOverlap() {}

    private static final class Chrom {
        final List<Long> starts = new ArrayList<>(), ends = new ArrayList<>();
        int at(long point) { return upperBound(starts,point) - upperBound(ends,point); }
        private static int upperBound(List<Long> sorted, long value) {
            int lo = 0, hi = sorted.size();
            while (lo < hi) {
                int mid = (lo + hi) >>> 1;
                if (sorted.get(mid) <= value) lo = mid + 1;
                else hi = mid;
            }
            return lo;
        }
    }

    static void write(AmpliconArchitectNative.Graph graph, Path bed, Path products, Map<String,Object> summary,
                      List<String> warnings) throws IOException {
        Map<String,Chrom> index = new HashMap<>();
        long repeats = 0;
        try (BufferedReader r = FollowupSupport.textReader(bed)) {
            int num = 0;
            for (String raw; (raw = r.readLine()) != null;) {
                String loc = bed + ":" + ++num;
                String line = raw.strip();
                if (line.isEmpty() || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ")) continue;
                String[] f = line.split("\t",4);
                if (f.length < 3) throw new IOException("Expected tab-separated chromosome, start and end in " + loc);
                long start = number(f[1],loc), end = number(f[2],loc);
                if (start < 0 || end <= start) throw new IOException("Provide positive-width half-open repeat intervals at " + loc);
                Chrom c = index.computeIfAbsent(f[0],k -> new Chrom());
                c.starts.add(start);
                c.ends.add(end);
                repeats++;
            }
        }
        for (Chrom c : index.values()) {
            Collections.sort(c.starts);
            Collections.sort(c.ends);
        }
        int edges = 0, either = 0, both = 0, intersectingContigs = 0;
        try (BufferedWriter w = Files.newBufferedWriter(products.resolve("junction-overlaps.tsv"))) {
            w.write("edge_id\ttype\tfrom_chrom\tfrom_pos\tfrom_strand\tto_chrom\tto_pos\tto_strand\tfrom_repeat_hits\tto_repeat_hits\teither_end\tboth_ends\n");
            int id = 0;
            for (var edge : graph.junctions()) {
                id++;
                if (edge.type().equals("concordant") || edge.type().equals("source") || edge.orientation().equals("source")) continue;
                var a = edge.from();
                var b = edge.to();
                Chrom left = index.get(a.chrom()), right = index.get(b.chrom());
                if (left != null || right != null) intersectingContigs++;
                int p = left == null ? 0 : left.at(a.pos()), q = right == null ? 0 : right.at(b.pos());
                boolean any = p > 0 || q > 0, all = p > 0 && q > 0;
                row(w,id,edge.type(),a.chrom(),a.pos(),a.strand(),b.chrom(),b.pos(),b.strand(),p,q,any,all);
                edges++;
                if (any) either++;
                if (all) both++;
            }
        }
        if (edges > 0 && intersectingContigs == 0)
            warnings.add("The repeat table has no contig names in common with the tested junctions. Check its assembly and naming.");
        summary.put("bed_records",repeats);
        summary.put("graph_breakpoint_records",graph.junctions().size());
        summary.put("tested_junctions",edges);
        summary.put("either_end",either);
        summary.put("both_ends",both);
    }
}
