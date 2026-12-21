/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P042 relative event times, with distinct eligibility for the gap and cumulative plots. */
final class SequenzaTrajectory {
    private SequenzaTrajectory() {}

    record Event(String tumor, String chrom, int start, int end, int major, int minor,
                 int pre, int post, double preClock, double postClock) {
        int n() { return pre+post; }
        String segment() { return chrom+":"+start+"-"+end; }
        double ratio() { return preClock+postClock>0 ? preClock/(preClock+postClock) : Double.NaN; }
    }

    static int chromosome(String c) throws IOException {
        if (c.equals("chrX")) return 23;
        if (c.equals("chrY")) return 24;
        if (c.startsWith("chr")) {
            int i = positive(c.substring(3),"chromosome");
            if (i<=22 && c.equals("chr"+i)) return i;
        }
        throw new IOException("Supply canonical chromosome names chr1 through chr22, chrX or chrY");
    }

    static int count(CSVRecord r, String name) throws IOException {
        String s = field(r,name);
        return s.equals("0") ? 0 : positive(s,name);
    }

    static Object display(double x) { return Double.isFinite(x) ? x : "NA"; }

    static double optional(CSVRecord r, String key, double max) throws IOException {
        String s = field(r,key);
        if (s.equals("NA") || s.equals("NaN")) return Double.NaN;
        double v = number(s,key);
        if (v<0 || v>max) throw new IOException("Out-of-range "+key+" at row "+r.getRecordNumber());
        return v;
    }

    static Map<String,Double> values(Pin file, String column, double max) throws IOException {
        Map<String,Double> out = new HashMap<>();
        try (var table = open(file.path(),"tumor_id",column)) {
            for (var r:table)
                if (out.put(field(r,"tumor_id"),optional(r,column,max))!=null)
                    throw new IOException("Duplicate tumor_id in "+column+" table");
        }
        file.check();
        return out;
    }

    private static boolean close(double x, double y) {
        return Double.isNaN(x) && Double.isNaN(y) || Math.abs(x-y)<=1e-10;
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> meta, List<String> warnings) throws Exception {
        Pin file = input(opts,"input");
        var events = new ArrayList<Event>();
        try (var table = open(file.path(),"tumor_id","chrom","start","end","majCN","minCN","n","pre","post",
                "pre_clock","post_clock","ratio","segment")) {
            for (var r:table) {
                String chr = field(r,"chrom");
                chromosome(chr);
                int start = positive(field(r,"start"),"start"), end = positive(field(r,"end"),"end");
                int pre = count(r,"pre"), post = count(r,"post"), n = positive(field(r,"n"),"n");
                double a = optional(r,"pre_clock",pre), b = optional(r,"post_clock",post);
                var e = new Event(field(r,"tumor_id"),chr,start,end,count(r,"majCN"),count(r,"minCN"),
                        pre,post,a,b);
                if (start>=end || e.major<=e.minor || (long)pre+post!=n || !field(r,"segment").equals(e.segment()))
                    throw new IOException("Check trajectory coordinates, copy numbers or counts at row "+r.getRecordNumber());
                if (Double.isNaN(a)!=Double.isNaN(b) ||
                        (pre>0 && post>0 && !close(a/pre,b/post)) || !close(e.ratio(),optional(r,"ratio",1))
                        || (Double.isFinite(e.ratio()) && !close(e.ratio(),pre/(double)n)))
                    throw new IOException("Inconsistent clock weights or ratio at trajectory row "+r.getRecordNumber());
                events.add(e);
            }
        }
        file.check();
        if (events.isEmpty()) throw new IOException("Supply trajectory rows with positive mutation counts");
        meta.put("input_sha256",file.sha256());
        warnings.add("Supplied counts only. A common positive weight cancels from the ratio. "
                +"Check the source mutations and signature assignments separately.");
        write(events,opts,dir,meta,warnings);
    }

    static void write(List<Event> events, Map<String,String> opts, Path dir, Map<String,Object> meta,
                      List<String> warnings) throws Exception {
        Map<String,Double> hrd = Map.of();
        if (opts.containsKey("hrd")) {
            var p = input(opts,"hrd");
            hrd = values(p,"prop",1);
            meta.put("hrd_sha256",p.sha256());
        }
        Map<String,List<Event>> groups = new TreeMap<>();
        Map<String,Integer> ranks = new HashMap<>();
        for (var e:events) {
            groups.computeIfAbsent(e.tumor,k->new ArrayList<>()).add(e);
            ranks.put(e.chrom,chromosome(e.chrom));
        }
        int undefined = 0, singletons = 0, missing = 0, empty = 0;
        try (var table = output(dir,"trajectory.tsv","tumor_id","chrom","start","end","majCN","minCN",
                     "n","pre","post","pre_clock","post_clock","ratio","segment");
             var gaps = output(dir,"gaps.tsv","tumor_id","n_segments","n_eligible","min_ratio","max_ratio",
                     "gap","hrd_prop","hrd_bin");
             var curves = output(dir,"cumulative.tsv","tumor_id","segment","ratio","cumulative","anchor")) {
            for (var entry:groups.entrySet()) {
                String tumor = entry.getKey();
                List<Event> rows = entry.getValue();
                rows.sort(Comparator.comparingInt((Event e)->ranks.get(e.chrom)).thenComparingInt(Event::start)
                        .thenComparingInt(Event::end));
                Event previous = null;
                var stats = new DoubleSummaryStatistics();
                var path = new ArrayList<Event>();
                for (var e:rows) {
                    if (previous!=null && previous.chrom.equals(e.chrom) && previous.end>e.start)
                        throw new IOException("Overlapping trajectory segments within a tumor. Check coordinate conventions");
                    previous = e;
                    double ratio = e.ratio();
                    table.printRecord(tumor,e.chrom,e.start,e.end,e.major,e.minor,e.n(),e.pre,e.post,
                            display(e.preClock),display(e.postClock),display(ratio),e.segment());
                    if (!Double.isFinite(ratio)) { undefined++; continue; }
                    if (e.major<2) continue;
                    if (ratio>0 && ratio<1) stats.accept(ratio);
                    if (e.n()>10) path.add(e);
                }
                if (stats.getCount()==0) empty++;
                if (stats.getCount()==1) singletons++;
                double prop = hrd.getOrDefault(tumor,Double.NaN);
                if (Double.isNaN(prop)) missing++;
                gaps.printRecord(tumor,rows.size(),stats.getCount(),display(stats.getMin()),display(stats.getMax()),
                        display(stats.getMax()-stats.getMin()),display(prop),Double.isNaN(prop) ? "NA" : prop>0.2 ? 1 : 0);
                path.sort(Comparator.comparingDouble(Event::ratio));
                double sum = 0;
                for (var e:path) {
                    sum += e.ratio();
                    curves.printRecord(tumor,e.segment(),e.ratio(),sum,0);
                }
                if (!path.isEmpty()) curves.printRecord(tumor,"NA",1,sum,1);
            }
        }
        meta.put("timed_segments",events.size());
        meta.put("undefined_ratios",undefined);
        meta.put("tumors",groups.size());
        meta.put("singleton_gaps",singletons);
        if (undefined>0) warnings.add(undefined+" undefined ratios. Check missing or zero SBS1 weights. "
                +"These rows remain in trajectory.tsv and are omitted from both summaries.");
        if (missing>0) warnings.add("HRD bin unavailable for "+missing+" samples. Supply matched --hrd prop values to annotate the gap table.");
        if (singletons>0) warnings.add(singletons+" gaps use a single eligible segment. Their zero range does not establish event synchrony.");
        if (empty>0) warnings.add(empty+" samples have no eligible non-endpoint ratios at majCN >= 2. Gap is NA.");
    }
}
