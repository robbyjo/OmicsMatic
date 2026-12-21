/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.cli.SequenzaTrajectory.*;

/** P042 segment timing for already called SNVs and indels. */
final class SequenzaTiming {
    private SequenzaTiming() {}

    private record Key(String tumor, String chrom) {}
    private record Region(String chrom, int start, int end) {
        boolean contains(Region r) {
            return chrom.equals(r.chrom) && start-1_000_000L<=r.start && end+1_000_000L>=r.end;
        }
        String id() { return chrom+":"+start+"-"+end; }
    }
    private record Weight(double sbs1, double sbs5) {}
    private static final class Segment {
        final String tumor;
        final Region region;
        final int major,minor;
        final String reason;
        int pre,post,methodsPost;
        Segment(String tumor,Region region,int major,int minor,String reason) {
            this.tumor=tumor;
            this.region=region;
            this.major=major;
            this.minor=minor;
            this.reason=reason;
        }
    }

    private static Region region(CSVRecord r,String chr,String lo,String hi) throws IOException {
        chromosome(chr);
        int start=positive(field(r,lo),lo),end=positive(field(r,hi),hi);
        if (start>=end) throw new IOException("Expected increasing coordinates at row "+r.getRecordNumber());
        return new Region(chr,start,end);
    }

    private static Map<String,Weight> signatures(Pin p) throws IOException {
        Map<String,Weight> result=new HashMap<>();
        try (var data=open(p.path(),"tumor_id","v3_1")) {
            boolean hasFive=data.getHeaderNames().contains("v3_5");
            for (var r:data) {
                double one=optional(r,"v3_1",100),five=hasFive ? optional(r,"v3_5",100) : Double.NaN;
                if (result.put(field(r,"tumor_id"),new Weight(one,five))!=null)
                    throw new IOException("Duplicate tumor_id in signature table");
            }
        }
        p.check();
        if (result.isEmpty()) throw new IOException("Supply SBS1 percentages in --signatures");
        return result;
    }

    private static List<Region> exclusions(Pin file) throws IOException {
        List<Region> bounds=new ArrayList<>();
        try (var data=open(file.path(),"chromosome","exclude_start","exclude_end")) {
            for (var r:data) bounds.add(region(r,field(r,"chromosome"),"exclude_start","exclude_end"));
        }
        if (bounds.isEmpty()) throw new IOException("Empty --centromeres. Supply exclusion bounds or omit this option");
        file.check();
        return bounds;
    }

    private static Map<Key,NavigableMap<Integer,Segment>> segments(Pin p,String specimen,List<Region> omit)
            throws IOException {
        Map<Key,NavigableMap<Integer,Segment>> index=new LinkedHashMap<>();
        boolean calls=specimen!=null;
        String[] header=calls ? new String[]{"chromosome","start.pos","end.pos","CNt","A","B","status"}
                : new String[]{"tumor_id","#CHROM","start_pos","end_pos","majCN","minCN"};
        try (var data=open(p.path(),header)) {
            for (var r:data) {
                String tumor=calls ? specimen : field(r,"tumor_id");
                Region q=calls ? region(r,"chr"+field(r,"chromosome"),"start.pos","end.pos")
                        : region(r,field(r,"#CHROM"),"start_pos","end_pos");
                int major=0,minor=0;
                String reason=null;
                if (calls && !field(r,"status").equals("CALLED")) {
                    if (!Set.of("EXCLUDED_Y","UNSUPPORTED_LEGACY_HAPLOID","UNDEFINED_SD","UNDEFINED","RATIO_ONLY")
                            .contains(r.get("status"))) throw new IOException("Unknown fit call status");
                    reason="NO_ALLELIC_CALL";
                } else {
                    major=count(r,calls ? "A" : "majCN");
                    minor=count(r,calls ? "B" : "minCN");
                    if (major<minor || (calls && (long)major+minor!=count(r,"CNt")))
                        throw new IOException("Inconsistent allele copy numbers at row "+r.getRecordNumber());
                    if (major==minor) reason="BALANCED";
                    else if (omit.stream().anyMatch(bound->bound.contains(q))) reason="CENTROMERE";
                }
                var map=index.computeIfAbsent(new Key(tumor,q.chrom),k->new TreeMap<>());
                if (map.put(q.start,new Segment(tumor,q,major,minor,reason))!=null)
                    throw new IOException("Duplicate segment start in a tumor and chromosome");
            }
        }
        p.check();
        if (index.isEmpty()) throw new IOException("No input segments");
        for (var map:index.values()) {
            int end=0;
            for (var s:map.values()) {
                if (s.region.start<end) throw new IOException("Resolve overlapping segments before assigning mutations");
                end=s.region.end;
            }
        }
        return index;
    }

    private static Map<String,Double> purity(Pin p,String specimen) throws IOException {
        Map<String,Double> out=new HashMap<>();
        try (var table=open(p.path(),"cellularity")) {
            boolean keyed=table.getHeaderNames().contains("tumor_id");
            if (!keyed && specimen==null) throw new IOException("Supply tumor_id in multi-sample purity data");
            for (var r:table) {
                double v=number(field(r,"cellularity"),"cellularity");
                if (!(v>0 && v<=1)) throw new IOException("Cellularity must be in (0,1]");
                if (out.put(keyed ? field(r,"tumor_id") : specimen,v)!=null)
                    throw new IOException("Expected one cellularity per tumor");
            }
        }
        p.check();
        if (out.isEmpty()) throw new IOException("Empty purity table");
        return out;
    }

    static void run(Map<String,String> opts, Path dir, Map<String,Object> meta, List<String> warnings)
            throws Exception {
        boolean calls=opts.containsKey("calls"), derive=opts.containsKey("purity");
        if (calls==opts.containsKey("segments"))
            throw new IOException("Supply exactly one of --segments or single-sample --calls");
        Map<String,Pin> pins=new LinkedHashMap<>();
        for (String k:List.of(calls ? "calls" : "segments","signatures","mutations","centromeres","purity")) {
            if ((k.equals("purity") || k.equals("centromeres")) && !opts.containsKey(k)) continue;
            var p=input(opts,k);
            pins.put(k,p);
            meta.put(k+"_sha256",p.sha256());
        }
        var weights=signatures(pins.get("signatures"));
        if (calls && weights.size()!=1)
            throw new IOException("Supply exactly one matching signature row for single-sample --calls");
        String specimen=calls ? weights.keySet().iterator().next() : null;
        var rho=derive ? purity(pins.get("purity"),specimen) : Map.<String,Double>of();
        List<Region> omit=pins.containsKey("centromeres") ? exclusions(pins.get("centromeres")) : List.of();
        var index=segments(pins.get(calls ? "calls" : "segments"),specimen,omit);
        if (omit.isEmpty()) warnings.add("Centromere filtering skipped. Supply --centromeres in the same assembly.");
        warnings.add("Keep mutation, sample and trajectory tables private. Use matched, prefiltered SNV and indel rows in a common assembly. Repeated rows count separately. "
                +"Review assignments.tsv for the script and Methods classifications. The script weights by SBS1 alone.");
        if (calls) warnings.add("All CALLED fit segments use the sole signature sample ID. Verify that both files describe the same specimen.");
        meta.put("mutation_copy_source",derive ? "vaf_normalCN_cellularity" : "mutCN");
        long total=0,assigned=0,unclassified=0;
        String[] header=derive ? new String[]{"tumor_id","#CHROM","POS","vaf","normalCN"}
                : new String[]{"tumor_id","#CHROM","POS","mutCN"};
        try (var data=open(pins.get("mutations").path(),header);
             var audit=output(dir,"assignments.tsv","row","tumor_id","#CHROM","POS","segment","mutCN","cutoff",
                     "script","methods","status")) {
            if (derive && data.getHeaderNames().contains("mutCN"))
                warnings.add("With --purity the supplied mutCN column is ignored. Omit --purity to use mutCN.");
            for (var r:data) {
                total++;
                String tumor=field(r,"tumor_id"),chrom=field(r,"#CHROM");
                chromosome(chrom);
                if (calls && !tumor.equals(specimen))
                    throw new IOException("Mutation tumor_id differs from the single --calls specimen");
                int pos=positive(field(r,"POS"),"POS");
                var map=index.get(new Key(tumor,chrom));
                var hit=map==null ? null : map.lowerEntry(pos);
                Segment s=hit!=null && pos<hit.getValue().region.end ? hit.getValue() : null;
                String reason=s==null ? "OUTSIDE" : s.reason;
                double cn=Double.NaN;
                if (derive) {
                    double vaf=number(field(r,"vaf"),"vaf");
                    if (vaf<0 || vaf>1) throw new IOException("Supply vaf fractions in [0,1]");
                    int normal=count(r,"normalCN");
                    Double v=rho.get(tumor);
                    if (v==null) throw new IOException("Supply matching purity for each mutation sample");
                    if (s!=null && !"NO_ALLELIC_CALL".equals(reason)) {
                        // Avoid rounding intermediate products across a strict cutoff.
                        var purity=BigDecimal.valueOf(v);
                        var mixture=purity.multiply(BigDecimal.valueOf((long)s.major+s.minor))
                                .add(BigDecimal.ONE.subtract(purity).multiply(BigDecimal.valueOf(normal)));
                        cn=BigDecimal.valueOf(vaf).multiply(mixture).divide(purity,MathContext.DECIMAL128).doubleValue();
                        if (!Double.isFinite(cn)) throw new IOException("Nonfinite mutation copy number. Check purity");
                    }
                } else {
                    cn=number(field(r,"mutCN"),"mutCN");
                    if (cn<0) throw new IOException("Negative mutation copy number");
                }
                String script="NA",methods="NA";
                double cutoff=Double.NaN;
                if (reason==null) {
                    assigned++;
                    cutoff=0.75*s.major;
                    if (cn>cutoff) {
                        s.pre=Math.incrementExact(s.pre);
                        script=methods="PRE";
                    } else {
                        s.post=Math.incrementExact(s.post);
                        script="POST";
                        if (cn>0.75 && cn<cutoff) {
                            s.methodsPost++;
                            methods="POST";
                        } else {
                            unclassified++;
                            methods="UNCLASSIFIED";
                        }
                    }
                }
                audit.printRecord(total,tumor,chrom,pos,s==null ? "NA" : s.region.id(),display(cn),
                        display(cutoff),script,methods,reason==null ? "ASSIGNED" : reason);
            }
        }
        if (total==0) throw new IOException("Empty mutations table");
        for (var p:pins.values()) p.check();
        var events=new ArrayList<Event>();
        int segments=0;
        try (var table=output(dir,"segments.tsv","tumor_id","segment","status","n","pre","post","methods_post",
                "methods_unclassified","v3_1","v3_5","sbs1_plus_5_percent")) {
            for (var map:index.values()) for (var s:map.values()) {
                segments++;
                int n=Math.addExact(s.pre,s.post);
                Weight weight=weights.getOrDefault(s.tumor,new Weight(Double.NaN,Double.NaN));
                double a=weight.sbs1,b=weight.sbs5;
                table.printRecord(s.tumor,s.region.id(),s.reason!=null ? s.reason : n==0 ? "NO_MUTATIONS" : "TIMED",
                        n,s.pre,s.post,s.methodsPost,s.post-s.methodsPost,display(a),display(b),display(a+b));
                if (n>0) events.add(new Event(s.tumor,s.region.chrom,s.region.start,s.region.end,s.major,s.minor,
                        s.pre,s.post,s.pre*a/100,s.post*a/100));
            }
        }
        meta.put("segments",segments);
        meta.put("mutation_rows",total);
        meta.put("assigned",assigned);
        meta.put("methods_unclassified",unclassified);
        if (assigned<total) warnings.add((total-assigned)+" unassigned mutations. Check sample IDs, strict interior coordinates "
                +"and segment eligibility in assignments.tsv.");
        if (unclassified>0) warnings.add(unclassified+" script POST calls fall outside the Methods open interval. "
                +"Review the UNCLASSIFIED rows before interpreting timings.");
        if (events.isEmpty()) warnings.add("No segment with eligible mutations. Check segments.tsv before using the empty summaries.");
        SequenzaTrajectory.write(events,opts,dir,meta,warnings);
    }
}
