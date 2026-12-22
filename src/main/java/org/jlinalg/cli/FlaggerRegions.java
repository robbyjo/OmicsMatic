/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Summaries of existing HPRC April 2022 assembly-space Flagger calls. */
final class FlaggerRegions {
    private FlaggerRegions() {}

    private static final List<String> LABELS = List.of("Err","Dup","Hap","Col","Unk");
    private static final Pattern SUBJECT = Pattern.compile("(?:HG|NA)[0-9]{3,6}");
    private static final Pattern CONTIG = Pattern.compile("((?:HG|NA)[0-9]{3,6})#([12])#[A-Za-z0-9_.-]+(?:#MT)?");
    private static final Pattern NUMBER = Pattern.compile("[0-9]+");
    private record Query(String id, String contig, long start, long end) {}
    private record Span(long start, long end, boolean flagged, boolean conflict, boolean multiple) {}

    private static long coordinate(String text) throws IOException {
        if (!NUMBER.matcher(text).matches()) throw new IOException("Use nonnegative integer BED coordinates");
        return Long.parseLong(text);
    }

    private static Map<String,List<Query>> readQueries(Path path) throws IOException {
        var bySubject = new LinkedHashMap<String,List<Query>>();
        var seen = new HashSet<String>();
        try (var t = open(path,"region","contig","start","end")) {
            for (var row : t) {
                String id = field(row,"region"), c = field(row,"contig");
                var matcher = CONTIG.matcher(c);
                long a = coordinate(field(row,"start")), b = coordinate(field(row,"end"));
                if (!id.matches("[A-Za-z0-9_.-]+") || !seen.add(id) || !matcher.matches() || a>=b)
                    throw new IOException("Check unique region IDs, HPRC contig and start < end at row "+row.getRecordNumber());
                bySubject.computeIfAbsent(matcher.group(1),k -> new ArrayList<>()).add(new Query(id,c,a,b));
            }
        }
        if (seen.isEmpty()) throw new IOException("Supply at least one region or omit --regions");
        return bySubject;
    }

    static void run(Path input, Map<String,String> opts, Path dir, Map<String,Object> manifest,
                    Map<String,Object> stats, List<String> warnings) throws IOException {
        var regions = opts.containsKey("regions") ? input(opts,"regions") : null;
        var queries = regions==null ? new LinkedHashMap<String,List<Query>>() : readQueries(regions.path());
        var tracks = new LinkedHashMap<String,Pin>();
        var digests = new LinkedHashMap<String,String>();
        try (var table = open(input,"subject","bed")) {
            for (var row : table) {
                String id = field(row,"subject");
                if (!SUBJECT.matcher(id).matches() || tracks.containsKey(id))
                    throw new IOException("Require unique HPRC sample IDs in tracks.tsv. Check "+id);
                var pin = Pin.read(input.resolveSibling(field(row,"bed")).normalize());
                tracks.put(id,pin);
                digests.put(id,pin.sha256());
            }
        }
        if (tracks.isEmpty() || !tracks.keySet().containsAll(queries.keySet()))
            throw new IOException("Provide an assembly BED for each requested subject in tracks.tsv");
        manifest.put("track_sha256",digests);
        manifest.put("release","HPRC APR_08_2022 FINAL_HIFI_BASED assembly BED");
        if (regions!=null) manifest.put("regions_sha256",regions.sha256());
        warnings.add("Table 5 reproduces row sums using end-start+1. For physical coverage use contigs.tsv "
                +"and regions.tsv, which count each covered base once using half-open BED coordinates.");
        Path exports = Files.createDirectory(dir.resolve("unreliable"));
        long contigCount = 0, queryCount = 0, missing = 0, gaps = 0, overlaps = 0, conflicts = 0, haplotypes = 0;
        try (var table5 = output(dir,"table5.tsv","sample","haplotype","erroneous","falsely_duplicated","haploid",
                        "collapsed","unknown","total_unreliable","total_unreliable_percent","total_length");
             var contigs = output(dir,"contigs.tsv","contig","start","end","covered_bp","hap_only_bp","flagged_bp",
                        "conflict_bp","multiple_bp","uncovered_bp","status");
             var windows = output(dir,"regions.tsv","region","contig","start","end","covered_bp","hap_only_bp",
                        "flagged_bp","conflict_bp","multiple_bp","uncovered_bp","status")) {
            for (var entry : tracks.entrySet()) {
                String id = entry.getKey();
                long[][] counts = new long[2][LABELS.size()];
                var blocks = readTrack(entry.getValue().path(),id,exports,counts);
                for (int i=0;i<2;i++) {
                    long[] v = counts[i];
                    long total = 0;
                    for (long n : v) total = Math.addExact(total,n);
                    if (total==0) continue;
                    long flagged = total-v[2];
                    table5.printRecord(id,i==0 ? "pat" : "mat",v[0],v[1],v[2],v[3],v[4],flagged,
                            Math.rint(10000.0*flagged/total)/100,total);
                    haplotypes++;
                }
                for (var part : blocks.entrySet()) {
                    var spans = part.getValue();
                    long end = spans.get(spans.size()-1).end;
                    var result = measure(spans,0,end);
                    result.emit(contigs,null,part.getKey(),0,end);
                    if (result.covered<end) gaps++;
                    if (result.multiple>0) overlaps++;
                    if (result.conflict>0) conflicts++;
                    contigCount++;
                }
                for (var q : queries.getOrDefault(id,List.of())) {
                    var result = measure(blocks.getOrDefault(q.contig,List.of()),q.start,q.end);
                    result.emit(windows,q.id,q.contig,q.start,q.end);
                    if (result.covered<q.end-q.start) missing++;
                    queryCount++;
                }
            }
        }
        for (var pin : tracks.values()) pin.check();
        if (regions!=null) regions.check();
        stats.put("subjects",tracks.size());
        stats.put("haplotypes",haplotypes);
        stats.put("contigs",contigCount);
        stats.put("contigs_with_gaps",gaps);
        stats.put("contigs_with_overlaps",overlaps);
        stats.put("contigs_with_conflicts",conflicts);
        stats.put("regions",queryCount);
        stats.put("incomplete_regions",missing);
        if (haplotypes!=2L*tracks.size()) warnings.add("Some subjects have one observed haplotype. Check the full BED files.");
        if (gaps+overlaps>0) warnings.add(gaps+" contigs have gaps and "+overlaps+" have overlapping rows. "
                +"Inspect conflict_bp and multiple_bp. A gap is unassessed.");
        if (missing>0) warnings.add(missing+" requested regions lack complete coverage. Check exact assembly contig "
                +"names and bounds before interpreting calls. NO_COVERAGE is not a reliable call.");
    }

    private static Map<String,List<Span>> readTrack(Path file, String id, Path exports, long[][] counts)
            throws IOException {
        var events = new TreeMap<String,TreeMap<Long,int[]>>();
        try (var reader = new BufferedReader(FollowupSupport.textReader(file));
             var all = Files.newBufferedWriter(exports.resolve(id+".bed"));
             var nuclear = Files.newBufferedWriter(exports.resolve(id+".no_MT.bed"))) {
            int line = 0;
            for (String s; (s=reader.readLine())!=null;) {
                line++;
                if (line==1 && s.startsWith("track ")) {
                    all.write(s+"\n");
                    nuclear.write(s+"\n");
                    continue;
                }
                String[] v = s.split("\t",-1);
                var contig = CONTIG.matcher(v[0]);
                if (v.length<4 || !contig.matches() || !contig.group(1).equals(id))
                    throw new IOException("Expected assembly BED for "+id+" with subject#phase#contig at line "+line);
                int k = LABELS.indexOf(v[3]);
                long a = coordinate(v[1]), b = coordinate(v[2]);
                if (k<0 || a>=b) throw new IOException("Check "+id+" BED line "+line+". Require start < end and "+LABELS);
                long[] hap = counts[Integer.parseInt(contig.group(2))-1];
                // Reproduce the publication's inclusive row totals independently of the BED sweep.
                hap[k] = Math.addExact(hap[k],Math.addExact(b-a,1));
                var points = events.computeIfAbsent(v[0],key -> new TreeMap<>());
                points.computeIfAbsent(a,key -> new int[LABELS.size()])[k]++;
                points.computeIfAbsent(b,key -> new int[LABELS.size()])[k]--;
                if (k!=2) {
                    all.write(s+"\n");
                    if (!v[0].endsWith("#MT")) nuclear.write(s+"\n");
                }
            }
        }
        if (events.isEmpty()) throw new IOException("Missing BED records for "+id);
        var result = new TreeMap<String,List<Span>>();
        for (var contig : events.entrySet()) {
            var spans = new ArrayList<Span>();
            int[] active = new int[LABELS.size()];
            long start = 0;
            for (var point : contig.getValue().entrySet()) {
                int depth = 0, kinds = 0;
                for (int n : active) {
                    depth += n;
                    if (n>0) kinds++;
                }
                if (depth>0) spans.add(new Span(start,point.getKey(),depth>active[2],kinds>1,depth>1));
                for (int k=0;k<active.length;k++) active[k] += point.getValue()[k];
                start = point.getKey();
            }
            result.put(contig.getKey(),spans);
        }
        return result;
    }

    private record Measurement(long covered,long flagged,long conflict,long multiple) {
        void emit(VariantScoreAnalysis.TableWriter out, String id, String contig, long start, long end) throws IOException {
            long gap = end-start-covered;
            String status = covered==0 ? "NO_COVERAGE" : gap>0 ? "INCOMPLETE" : conflict>0 ? "CONFLICT"
                    : flagged>0 ? "FLAGGED" : "HAP_ONLY";
            if (id==null) out.printRecord(contig,start,end,covered,covered-flagged,flagged,conflict,multiple,gap,status);
            else out.printRecord(id,contig,start,end,covered,covered-flagged,flagged,conflict,multiple,gap,status);
        }
    }

    private static Measurement measure(List<Span> spans,long start,long end) {
        int lo = 0, hi = spans.size();
        while (lo<hi) {
            int mid = (lo+hi)>>>1;
            if (spans.get(mid).end<=start) lo = mid+1;
            else hi = mid;
        }
        long covered = 0, flagged = 0, conflicts = 0, multiple = 0;
        for (int i=lo;i<spans.size();i++) {
            var span = spans.get(i);
            if (span.start>=end) break;
            long size = Math.min(end,span.end)-Math.max(start,span.start);
            covered += size;
            if (span.flagged) flagged += size;
            if (span.conflict) conflicts += size;
            if (span.multiple) multiple += size;
        }
        return new Measurement(covered,flagged,conflicts,multiple);
    }
}
