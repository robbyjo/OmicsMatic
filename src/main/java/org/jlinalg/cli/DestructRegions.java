/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import jdistlib.Normal;
import jdistlib.Wilcoxon;

/** Reconstructs source-defined regional subsets from previously reviewed human breakpoints. */
final class DestructRegions {
    private DestructRegions() { }
    private record Interval(long start, long end) {
        Interval { if (start<0 || end<start) throw new IllegalArgumentException("Invalid interval "+start+".."+end); }
        boolean contains(long position) { return start<=position && position<=end; }
        long overlap(long low,long high) { return Math.max(0,Math.min(end,high)-Math.max(start,low)); }
    }
    private record Geometry(Map<String,Set<Interval>> amplicons, Interval window, List<Interval> regions) { }
    private static final class Counts {
        long deletions,longDeletions,smallDups,endpointDups,fullDups,locationDel,locationDup;
        final List<Double> deletionFraction=new ArrayList<>();
        final Map<String,Map<String,Long>> ampliconTypes=new TreeMap<>();
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || args.length==1 && Set.of("help","-h","--help").contains(args[0])) {
            out.print("""
                    destruct region-summary --input REVIEW/results/predictions.tsv --bins BIN_INFO.csv
                      --regions REGIONS.tsv --chromosome CHR --bin-start-before BP --out NEW [--baseline POPULATION]
                    Reads the original chr,start,end,amplicon_id bin columns and chromosome,start,end region columns.
                    Counts only single-population, same-amplicon events. Both ends must be in the bin window for
                    count panels; one end suffices in the location panels. Small duplication <5,000 bp and large
                    deletion >10,000 bp. Events and per-population counts retain the two endpoint definitions.
                    """);
            return 0;
        }
        try {
            var opts=FollowupSupport.options(args,Set.of("input","bins","regions","chromosome","bin-start-before","baseline","out"));
            return VariantScoreAnalysis.execute("DeStruct","region-summary",opts,out,err,
                    (work,manifest,warnings)->summarize(opts,work,manifest,warnings));
        } catch (IllegalArgumentException ex) { err.println("FAIL2. "+ex.getMessage()+". See destruct region-summary --help.");return 2; }
    }

    private static Geometry geometry(Path bins,Path regions,String chromosome,long upper) throws IOException {
        Map<String,Set<Interval>> amplicons=new TreeMap<>();
        long low=Long.MAX_VALUE,high=-1;
        var format=CSVFormat.DEFAULT.builder().setHeader().setSkipHeaderRecord(true).get();
        try (var input=FollowupSupport.textReader(bins);var table=format.parse(input)) {
            if (!table.getHeaderNames().containsAll(List.of("chr","amplicon_id","start","end"))) throw new IOException("Missing required bin columns");
            for (var row:table) {
                String contig=row.get("chr");
                String locus=row.get("amplicon_id");
                int colon=locus.lastIndexOf(':'), dash=locus.indexOf('-',colon+1);
                if (colon<1 || dash<=colon+1 || !locus.substring(0,colon).equals(contig))
                    throw new IOException("Invalid amplicon_id "+locus+" at bin row "+row.getRecordNumber());
                amplicons.computeIfAbsent(contig,k->new LinkedHashSet<>()).add(new Interval(Long.parseLong(locus.substring(colon+1,dash)),Long.parseLong(locus.substring(dash+1))));
                Interval bin=new Interval(Long.parseLong(row.get("start")),Long.parseLong(row.get("end")));
                if (contig.equals(chromosome) && bin.start<upper) { low=Math.min(low,bin.start);high=Math.max(high,bin.end); }
            }
        }
        if (high<0) throw new IOException("No eligible source bins for "+chromosome+" before "+upper);
        var intervals=new ArrayList<Interval>();
        try (var t=new GwasE2gTsv(regions,"chromosome","start","end")) {
            while(t.next()) if (t.get("chromosome").equals(chromosome))
                intervals.add(new Interval(Long.parseLong(t.get("start")),Long.parseLong(t.get("end"))));
        }
        if (intervals.isEmpty()) throw new IOException("The supplied region table has no entries for "+chromosome);
        intervals.sort(Comparator.comparingLong(Interval::start));
        var merged=new ArrayList<Interval>();
        for (Interval r:intervals) {
            if (!merged.isEmpty() && r.start<=merged.get(merged.size()-1).end) {
                Interval prior=merged.remove(merged.size()-1);
                merged.add(new Interval(prior.start,Math.max(prior.end,r.end)));
            } else merged.add(r);
        }
        return new Geometry(amplicons,new Interval(low,high),merged);
    }

    private static void summarize(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        String chr=FollowupSupport.required(opts,"chromosome");
        Path bins=Path.of(FollowupSupport.required(opts,"bins")),regions=Path.of(FollowupSupport.required(opts,"regions"));
        Geometry g=geometry(bins,regions,chr,Long.parseLong(FollowupSupport.required(opts,"bin-start-before")));
        manifest.put("bins_sha256",FollowupSupport.hash(bins));manifest.put("regions_sha256",FollowupSupport.hash(regions));
        manifest.put("window_start",g.window.start);manifest.put("window_end",g.window.end);
        Map<String,Counts> groups=new TreeMap<>();
        try (var input=new GwasE2gTsv(Path.of(FollowupSupport.required(opts,"input")),"prediction_id","single_population","n_samples",
                    "chromosome_1","position_1","chromosome_2","position_2","type");
             var events=VariantScoreAnalysis.output(dir,"events.tsv","prediction_id","population","chromosome","position_1","position_2",
                    "type","span_bp","overlap_bp","first_endpoint_in_region","second_endpoint_in_region","either_endpoint","full_span",
                    "overlap_fraction","both_in_window","location_panel")) {
            while (input.next()) {
                if (!input.get("n_samples").equals("1")) continue;
                String population=input.get("single_population");
                if (population.isBlank() || population.equals("NA")) throw new IOException("Missing population for single-population call on row "+input.line());
                Counts c=groups.computeIfAbsent(population,k->new Counts());
                String contig=input.get("chromosome_1");
                if (!contig.equals(input.get("chromosome_2"))) continue;
                long a=Long.parseLong(input.get("position_1")), b=Long.parseLong(input.get("position_2"));
                if (a<0 || b<0) throw new IOException("Negative breakpoint position on row "+input.line());
                if (g.amplicons.getOrDefault(contig,Set.of()).stream().noneMatch(r->r.contains(a)&&r.contains(b))) continue;
                String type=input.get("type");
                c.ampliconTypes.computeIfAbsent(contig,k->new TreeMap<>()).merge(type,1L,Long::sum);
                if (!contig.equals(chr)) continue;
                boolean in1=g.window.contains(a),in2=g.window.contains(b);
                if (!in1 && !in2) continue;
                boolean both=in1 && in2;
                long l=Math.min(a,b),h=Math.max(a,b),span=h-l;
                long overlap=g.regions.stream().mapToLong(r->r.overlap(l,h)).sum();
                boolean e1=g.regions.stream().anyMatch(r->r.contains(a)),e2=g.regions.stream().anyMatch(r->r.contains(b));
                boolean full=span>0 && overlap==span;
                double fraction=span>0 ? (double)overlap/span : Double.NaN;
                boolean deletion=type.equals("deletion"),dup=type.equals("duplication") && span<5000;
                if (deletion) c.locationDel++;
                if (dup) c.locationDup++;
                if (both && deletion) {
                    c.deletions++;
                    if (span>10000) c.longDeletions++;
                    if (span>0) c.deletionFraction.add(fraction);
                }
                if (both && dup) { c.smallDups++; if (e1||e2) c.endpointDups++; if (full) c.fullDups++; }
                events.printRecord(input.get("prediction_id"),population,chr,a,b,type,span,overlap,e1,e2,e1||e2,full,
                        Double.isFinite(fraction)?Double.toString(fraction):"NA",both,deletion||dup);
            }
        }
        try (var out=VariantScoreAnalysis.output(dir,"counts.tsv","population","deletions","deletions_gt_10000","duplications_lt_5000",
                "duplications_either_endpoint","duplications_full_span","location_deletions","location_small_duplications","finite_deletion_overlaps","median_deletion_overlap")) {
            for (var e:groups.entrySet()) {
                Counts c=e.getValue();
                c.deletionFraction.sort(Double::compare);
                int n=c.deletionFraction.size();
                String median=n==0 ? "NA" : Double.toString((c.deletionFraction.get((n-1)/2)+c.deletionFraction.get(n/2))/2);
                out.printRecord(e.getKey(),c.deletions,c.longDeletions,c.smallDups,c.endpointDups,c.fullDups,c.locationDel,c.locationDup,n,median);
            }
        }
        try (var out=VariantScoreAnalysis.output(dir,"amplicon-counts.tsv","population","chromosome","type","predictions")) {
            for (var population:groups.entrySet()) {
                for (var contig:g.amplicons.keySet()) {
                    Map<String,Long> observed=population.getValue().ampliconTypes.getOrDefault(contig,Map.of());
                    var types=new TreeSet<>(List.of("deletion","duplication","inversion"));
                    types.addAll(observed.keySet());
                    for (String type:types) out.printRecord(population.getKey(),contig,type,observed.getOrDefault(type,0L));
                }
            }
        }
        if (opts.containsKey("baseline")) compare(groups,opts.get("baseline"),dir,warnings);
    }

    private static void compare(Map<String,Counts> groups,String baseline,Path dir,List<String> warnings) throws IOException {
        Counts reference=groups.get(baseline);
        if (reference==null) throw new IOException("Baseline population absent: "+baseline);
        try (var out=VariantScoreAnalysis.output(dir,"deletion-tests.tsv","baseline","population","n_baseline","n_population","u_baseline","method","two_sided_p")) {
            for (var e:groups.entrySet()) {
                if (e.getKey().equals(baseline)) continue;
                List<Double> x=reference.deletionFraction,y=e.getValue().deletionFraction;
                int n=x.size(),m=y.size();
                if (n==0 || m==0) {
                    warnings.add("No finite deletion overlaps for "+baseline+" versus "+e.getKey()+". Check counts.tsv.");
                    out.printRecord(baseline,e.getKey(),n,m,"NA","unavailable","NA");continue;
                }
                var ties=new TreeMap<Double,int[]>();
                for (double v:x) ties.computeIfAbsent(v,k->new int[2])[0]++;
                for (double v:y) ties.computeIfAbsent(v,k->new int[2])[1]++;
                double u=0,tieCorrection=0;long yBelow=0;
                for (int[] bin:ties.values()) {
                    double t=(double)bin[0]+bin[1];
                    tieCorrection+=t*(t-1)*(t+1);
                    u+=bin[0]*(yBelow+0.5*bin[1]); yBelow+=bin[1];
                }
                double pairs=(double)n*m, p;
                String method;
                if (Math.min(n,m)<=8 && tieCorrection==0) {
                    method="exact";
                    p=2*new Wilcoxon(n,m).cumulative(Math.min(u,pairs-u),true,false);
                } else {
                    method="asymptotic-tie-continuity";
                    double total=(double)n+m;
                    double variance=pairs/12*(total+1-tieCorrection/(total*(total-1)));
                    double z=Math.abs(u-pairs/2)-0.5;
                    p=variance<=0 ? 1 : 2*Normal.cumulative(z/Math.sqrt(variance),0,1,false,false);
                }
                out.printRecord(baseline,e.getKey(),n,m,u,method,Math.min(1,p));
            }
        }
    }
}
