/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.math.BigDecimal;
import jdistlib.ChiSquare;
import jdistlib.Normal;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** Numerical analyses of supplied event estimates and already called cell-level observations. */
final class CloneTrackingCli {
    private CloneTrackingCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                clone-tracking isis --input reads.fq[.gz] (--mates R2.fq[.gz] | --read 1|2)
                  --manifest panel.txt --build hg38|hg19 --layout read1|read2 --profile truseq|msr22 --out NEW
                  Align human cancer panel reads to supplied targets. Check docs/literature/isis.md for
                  assumptions and differences. Original Isis and the R006 study run remain skipped.
                clone-tracking tapestri-cells --input single-run.h5 --out NEW
                  Recalculate DNA cell calls from all barcodes in a v2 human Tapestri H5.
                clone-tracking tapestri-variants --input single-run.h5 --out NEW
                  Calculate genotype masks, cell and variant QC and export retained 0/1/2/NA matrices.
                  See docs/literature/tapestri.md for assumptions and disagreements. Original processing skipped.
                clone-tracking track --input estimates.tsv [--cutoff 2.3263478740408408] --out NEW
                  One subject per table. Header event then sample.fraction, sample.se pairs in time order.
                clone-tracking cells --input cells.tsv --markers metadata.tsv --filter both|either --out NEW
                  One specimen. Header cell then marker IDs. Values 0, 1, 2 or NA.
                clone-tracking recurrence --input events.tsv --subjects subjects.tsv --genes genes.tsv --out NEW
                  Count distinct patients in reviewed human cohorts. VAF >= 0.02 and eligible gene and variant.
                  Frequency-only individuals contribute to prevalence but cannot establish recurrence.
                clone-tracking recurrence-table --input R006.xlsx --out NEW
                  Check the published Table 1 frequencies and Table 3 panel. See docs/literature/aml-recurrence.md.
                clone-tracking recurrence-compare --source cohorts --input events.tsv --subjects subjects.tsv --genes genes.tsv --out NEW
                clone-tracking recurrence-compare --source r006 --input R006.xlsx --out NEW
                  Two-sided Fisher tests for recurrent genes at >=4% discovery frequency. Check WARNINGS.md.
                  The R006 workbook audit uses 323 comparators. Figure 1c labels 762. See docs/literature/aml-comparison.md.
                clone-tracking recurrence-audit --source r006 --input R006.xlsx --out NEW
                clone-tracking recurrence-audit --source table --input frequencies.tsv --comparison-n 323,531,762
                  [--scan-max 762] [--relax-decimals 0] --out NEW
                  Check rounded percentages and two-sided Fisher labels. Keep trailing zeros in percent and P.
                  Candidate counts are conditional. See docs/literature/frequency-audit.md and WARNINGS.md.
                clone-tracking screen --input reviewed.tsv --out NEW
                  Apply reported R006 exome event filters to supplied numerical annotations.
                Research only. Inspect WARNINGS.md. SKIP3 restore inputs. FAIL2 correct data or flags.
                See docs/literature/clone-tracking.md.""");
            return 0;
        }
        try {
            Set<String> keys = switch (args[0]) {
                case "isis" -> Set.of("input","mates","read","manifest","build","layout","profile","out");
                case "tapestri-cells","tapestri-variants" -> Set.of("input","out");
                case "track" -> Set.of("input","out","cutoff");
                case "cells" -> Set.of("input","out","markers","filter");
                case "screen","recurrence-table" -> Set.of("input","out");
                case "recurrence-audit" -> Set.of("input","source","comparison-n","scan-max","relax-decimals","out");
                case "recurrence-compare" -> Set.of("input","source","subjects","genes","out");
                case "recurrence" -> Set.of("input","subjects","genes","out");
                default -> throw new IOException("Choose isis, track, cells, screen, recurrence, recurrence-table, recurrence-compare, recurrence-audit, tapestri-cells or tapestri-variants");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            if (args[0].equals("isis")) return IsisPanel.run(opts,out,err);
            if (args[0].startsWith("tapestri-")) return TapestriH5.run(args[0],opts,out,err);
            return execute("clone-tracking",args[0],opts,out,err,(dir,m,w)->{
                var file = input(opts,"input");
                switch (args[0]) {
                    case "track" -> track(file.path(),dir,opts,m,w);
                    case "cells" -> cells(file.path(),dir,opts,m,w);
                    case "screen" -> screen(file.path(),dir,m,w);
                    case "recurrence-audit" -> FrequencyAudit.run(file,dir,opts,m,w);
                    case "recurrence-compare" -> AmlComparison.run(file,dir,opts,m,w);
                    case "recurrence" -> AmlRecurrence.count(file,dir,opts,m,w);
                    case "recurrence-table" -> AmlRecurrence.published(file,dir,m,w);
                }
                file.check();
                m.put("input_sha256",file.sha256());
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See clone-tracking --help.");
            return 2;
        }
    }

    private static String id(String s) throws IOException {
        if (s.isBlank() || !s.equals(s.strip()) || s.equals("NA") || s.chars().anyMatch(Character::isISOControl))
            throw new IOException("Use unique, nonmissing single-line identifiers");
        return s;
    }

    private record Event(String name, double[] fraction, double[] error) {}
    private static final class Cluster {
        final List<Event> members;
        final double[] fraction, error;
        final double total;
        Cluster(List<Event> events) {
            members = events;
            int n = events.get(0).fraction.length;
            fraction = new double[n];
            error = new double[n];
            for (int i=0; i<n; i++) {
                double sum = 0, weights = 0;
                for (Event e : members) {
                    double weight = 1/(e.error[i]*e.error[i]);
                    sum += e.fraction[i]*weight;
                    weights += weight;
                }
                fraction[i] = sum/weights;
                error[i] = 1/Math.sqrt(weights);
            }
            total = Arrays.stream(fraction).sum();
        }
        String first() { return members.get(0).name; }
    }

    // Combine two-sided normal probabilities within each half of a proposed merger.
    private static double combined(Cluster group, int i, double center) {
        double statistic = 0;
        for (Event e : group.members) {
            double z = Math.abs(e.fraction[i]-center)/e.error[i];
            double logP = Math.min(0,Math.log(2)+Normal.cumulative(z,0,1,false,true));
            statistic -= 2*logP;
        }
        return ChiSquare.cumulative(statistic,2*group.members.size(),false,false);
    }

    private static double distance(Cluster a, Cluster b) throws IOException {
        double worst = 1;
        for (int i=0; i<a.fraction.length; i++) {
            double x = 1/(a.error[i]*a.error[i]), y = 1/(b.error[i]*b.error[i]);
            double center = (a.fraction[i]*x+b.fraction[i]*y)/(x+y);
            worst = Math.min(worst,Math.min(combined(a,i,center),combined(b,i,center)));
        }
        if (!(worst>=0 && worst<=1)) throw new IOException("Invalid separation. Inspect supplied uncertainties.");
        return worst==0 ? Double.POSITIVE_INFINITY : Math.max(0,-Normal.quantile(worst/2,0,1,true,false));
    }

    private static List<Cluster> cluster(List<Event> events, double cutoff, Path dir) throws IOException {
        int n = events.size();
        Cluster[] live = new Cluster[n];
        double[][] d = new double[n][n];
        for (int j=0; j<n; j++) {
            live[j] = new Cluster(List.of(events.get(j)));
            for (int i=0; i<j; i++) d[i][j] = distance(live[i],live[j]);
        }
        try (var log=output(dir,"merges.tsv","step","left_event","right_event","distance","events")) {
            int step = 0;
            while (true) {
                int left=-1, right=-1;
                double best=cutoff;
                for (int i=0; i<n; i++) if (live[i]!=null)
                    for (int j=i+1; j<n; j++) if (live[j]!=null && d[i][j]<best) {
                        best=d[i][j];
                        left=i;
                        right=j;
                    }
                if (left<0) break;
                var merged = new ArrayList<>(live[right].members);
                merged.addAll(live[left].members);
                log.printRecord(++step,live[left].first(),live[right].first(),best,merged.size());
                live[left]=null;
                live[right]=new Cluster(merged);
                for (int i=0; i<n; i++) if (i!=right && live[i]!=null)
                    d[Math.min(i,right)][Math.max(i,right)]=distance(live[right],live[i]);
            }
        }
        return Arrays.stream(live).filter(Objects::nonNull).toList();
    }

    // Reproduce the public initial tree's parent compatibility and its single transitivity pass.
    private static int[] parents(List<Cluster> clusters) {
        int n=clusters.size();
        BitSet[] children=new BitSet[n];
        var available=new BitSet(n);
        available.set(0,n);
        for (int i=0; i<n; i++) {
            children[i]=new BitSet(n);
            var parent=clusters.get(i);
            for (int j=0; j<n; j++) {
                var child=clusters.get(j);
                if (parent.total<=child.total) continue;
                boolean fits=true;
                for (int s=0; s<parent.fraction.length; s++)
                    if (parent.fraction[s]+1.5*parent.error[s] <= child.fraction[s]-1.5*child.error[s]) fits=false;
                if (fits) children[i].set(j);
            }
        }
        for (int i=0; i<n; i++) {
            var initial=(BitSet)children[i].clone();
            for (int j=initial.nextSetBit(0); j>=0; j=initial.nextSetBit(j+1)) children[i].or(children[j]);
        }
        int[] parents=new int[n];
        attach(clusters,children,available,-1,parents);
        return parents;
    }

    private static void attach(List<Cluster> all, BitSet[] children, BitSet available, int parent, int[] parents) {
        var roots=(BitSet)available.clone();
        for (int i=available.nextSetBit(0); i>=0; i=available.nextSetBit(i+1)) roots.andNot(children[i]);
        var order=roots.stream().boxed().sorted(Comparator.comparingDouble((Integer i)->all.get(i).total).reversed()).toList();
        for (int i : order) {
            parents[i]=parent;
            var group=(BitSet)children[i].clone();
            group.and(available);
            if (!group.isEmpty()) attach(all,children,group,i,parents);
            available.andNot(children[i]);
        }
    }

    private static void track(Path file, Path dir, Map<String,String> opts, Map<String,Object> m, List<String> w)
            throws IOException {
        double cutoff=FollowupSupport.number(opts,"cutoff",2.3263478740408408);
        if (!(cutoff>0 && Double.isFinite(cutoff))) throw new IOException("Use a finite positive cutoff");
        List<String> samples=new ArrayList<>();
        Set<String> ids=new HashSet<>();
        List<Event> events=new ArrayList<>();
        try (var input=open(file,"event")) {
            var h=input.getHeaderNames();
            if (!h.get(0).equals("event") || h.size()<5 || h.size()%2==0)
                throw new IOException("Begin with event followed by at least two paired sample.fraction and sample.se columns");
            for (int j=1; j<h.size(); j+=2) {
                String name=h.get(j);
                if (!name.endsWith(".fraction")) throw new IOException("Expected sample.fraction");
                String sample=id(name.substring(0,name.length()-9));
                if (!h.get(j+1).equals(sample+".se")) throw new IOException("Pair each sample with its uncertainty");
                samples.add(sample);
            }
            for (var row : input) {
                String event=id(field(row,"event"));
                if (!ids.add(event)) throw new IOException("Duplicate event at row "+row.getRecordNumber());
                if (ids.size()>1000) throw new IOException("The unbatched analysis supports up to 1000 events");
                var x=new double[samples.size()];
                var se=new double[x.length];
                for (int j=0; j<x.length; j++) {
                    x[j]=number(row.get(2*j+1),"fraction");
                    se[j]=number(row.get(2*j+2),"se");
                    if (x[j]<0 || x[j]>1 || se[j]<1e-12 || se[j]>1e6)
                        throw new IOException("Expected fractions in [0,1] and SE in [1e-12,1e6] on row "+row.getRecordNumber());
                }
                events.add(new Event(event,x,se));
            }
        }
        if (events.isEmpty()) throw new IOException("Supply at least one event");
        List<Cluster> clusters=cluster(events,cutoff,dir);
        int[] parents=parents(clusters);
        int violations=0;
        try (var members=output(dir,"members.tsv","event","cluster");
             var summary=output(dir,"clusters.tsv","cluster","initial_parent","events","first","last","change");
             var estimates=output(dir,"trajectories.tsv","cluster","sample","fraction","se","child_lower_sum","parent_upper","violation")) {
            for (int i=0; i<clusters.size(); i++) {
                var c=clusters.get(i);
                for (var e : c.members) members.printRecord(e.name,i+1);
                double start=c.fraction[0], end=c.fraction[samples.size()-1];
                summary.printRecord(i+1,parents[i]<0?"NA":parents[i]+1,c.members.size(),start,end,end-start);
                for (int s=0; s<samples.size(); s++) {
                    double sum=0, upper=c.fraction[s]+1.5*c.error[s];
                    for (int j=0; j<clusters.size(); j++) if (parents[j]==i) {
                        var child=clusters.get(j);
                        sum+=Math.max(0,child.fraction[s]-1.5*child.error[s]);
                    }
                    if (sum>upper) violations++;
                    estimates.printRecord(i+1,samples.get(s),c.fraction[s],c.error[s],sum,upper,sum>upper?1:0);
                }
            }
        }
        m.put("cutoff",cutoff);
        m.put("samples",samples.size());
        m.put("events",events.size());
        m.put("clusters",clusters.size());
        m.put("violations",violations);
        w.add("Research only. Check input estimates, visit order and uncertainties. Initial groupings do not establish a lineage. R006's custom settings were not assumed.");
        if (violations>0) w.add(violations+" parent/sample rows violate the child-sum constraint. Check trajectories.tsv. No cluster was silently removed.");
    }

    private static boolean flag(CSVRecord row, String key) throws IOException {
        return switch(field(row,key)) {
            case "1" -> true;
            case "0" -> false;
            default -> throw new IOException("Use explicit 0 or 1 for "+key+" at row "+row.getRecordNumber());
        };
    }
    private static BigDecimal numeric(CSVRecord row, String key, boolean proportion) throws IOException {
        BigDecimal x=new BigDecimal(field(row,key));
        if (x.signum()<0 || (proportion && x.compareTo(BigDecimal.ONE)>0))
            throw new IOException("Invalid "+key+" at row "+row.getRecordNumber());
        return x;
    }

    // R006 exome review, separate from the undisclosed adjustments to SuperFreq.
    private static void screen(Path file, Path dir, Map<String,Object> m, List<String> w) throws IOException {
        var seen=new HashSet<List<String>>();
        int pass=0;
        try (var records=open(file,"sample","event","quality","max_population_af","normal_present","alt_count","vaf","coding","splice_distance");
             var out=output(dir,"screen.tsv","sample","event","decision")) {
            for (var row : records) {
                String sample=id(field(row,"sample")), event=id(field(row,"event"));
                if (!seen.add(List.of(sample,event))) throw new IOException("Duplicate event within a sample");
                var reasons=new ArrayList<String>();
                if (numeric(row,"quality",false).compareTo(BigDecimal.valueOf(100))<0) reasons.add("quality");
                if (numeric(row,"max_population_af",true).compareTo(new BigDecimal("0.0001"))>=0) reasons.add("population");
                if (flag(row,"normal_present")) reasons.add("normal");
                if (numeric(row,"alt_count",false).intValueExact()<4) reasons.add("count");
                if (numeric(row,"vaf",true).compareTo(new BigDecimal("0.02"))<0) reasons.add("vaf");
                int distance=field(row,"splice_distance").equals("NA") ? Integer.MAX_VALUE :
                        numeric(row,"splice_distance",false).intValueExact();
                if (!flag(row,"coding") && distance>3) reasons.add("location");
                if (reasons.isEmpty()) pass++;
                out.printRecord(sample,event,reasons.isEmpty()?"pass":String.join(",",reasons));
            }
        }
        if (seen.isEmpty()) throw new IOException("No event rows");
        m.put("tested",seen.size());
        m.put("passed",pass);
        w.add("Exome review only. Use precomputed human SNV annotations. No variant calling or clonality estimation was performed.");
        if (pass==0) w.add("No observations passed. Check units and upstream exclusions.");
    }

    private record Marker(boolean nonsynonymous, boolean intronic, boolean reviewed, BigDecimal vaf) {}

    private static void cells(Path file, Path dir, Map<String,String> opts, Map<String,Object> m, List<String> w)
            throws IOException {
        var markerFile=input(opts,"markers");
        String filter=FollowupSupport.required(opts,"filter");
        if (!Set.of("both","either").contains(filter)) throw new IOException("Specify --filter both or either");
        var markers=new LinkedHashMap<String,Marker>();
        try (var table=open(markerFile.path(),"marker","nonsynonymous","intronic","reviewed","vaf")) {
            for (var row:table) {
                var marker=new Marker(flag(row,"nonsynonymous"),flag(row,"intronic"),flag(row,"reviewed"),numeric(row,"vaf",true));
                if (markers.put(id(field(row,"marker")),marker)!=null) throw new IOException("Repeated marker");
            }
        }
        markerFile.check();
        List<String> order;
        List<byte[]> calls=new ArrayList<>();
        int[] observed=new int[markers.size()];
        Set<String> names=new HashSet<>();
        try (var matrix=open(file,"cell")) {
            var h=matrix.getHeaderNames();
            order=h.subList(1,h.size());
            if (!h.get(0).equals("cell") || order.isEmpty() || !markers.keySet().equals(new HashSet<>(order)))
                throw new IOException("Require cell followed by exactly the supplied marker identifiers");
            for (var row:matrix) {
                if (!names.add(id(field(row,"cell")))) throw new IOException("Repeated cell");
                var codes=new byte[observed.length];
                for (int j=0; j<codes.length; j++) {
                    codes[j]=switch(row.get(j+1)) {
                        case "0" -> 0;
                        case "1","2" -> 1;
                        case "NA" -> -1;
                        default -> throw new IOException("Expected categorical 0, 1, 2 or NA on row "+row.getRecordNumber());
                    };
                    if (codes[j]>=0) observed[j]++;
                }
                calls.add(codes);
            }
        }
        if (calls.isEmpty()) throw new IOException("Supply cell calls");
        List<Integer> selected=new ArrayList<>();
        try (var out=output(dir,"markers.tsv","marker","observed","cells","vaf","low_vaf","low_call_rate","decision","bit")) {
            for (int j=0; j<observed.length; j++) {
                Marker marker=markers.get(order.get(j));
                boolean low=marker.vaf.compareTo(new BigDecimal("0.01"))<0, sparse=2L*observed[j]<calls.size();
                String decision=!marker.nonsynonymous || marker.intronic ? "annotation" : !marker.reviewed ? "unreviewed" :
                        (filter.equals("both") ? low && sparse : low || sparse) ? "threshold" : "keep";
                if (decision.equals("keep")) selected.add(j);
                out.printRecord(order.get(j),observed[j],calls.size(),marker.vaf,low,sparse,decision,
                        decision.equals("keep")?selected.size():"NA");
            }
        }
        int complete=0;
        var profiles=new TreeMap<String,Integer>();
        for (byte[] row:calls) {
            if (selected.isEmpty()) break;
            var key=new StringBuilder();
            for (int j:selected) {
                if (row[j]<0) break;
                key.append(row[j]);
            }
            if (key.length()!=selected.size()) continue;
            profiles.merge(key.toString(),1,Integer::sum);
            complete++;
        }
        try (var out=output(dir,"profiles.tsv","profile","cells","complete_cells","all_cells","fraction_complete","fraction_all")) {
            for (var entry:profiles.entrySet()) {
                int n=entry.getValue();
                out.printRecord(entry.getKey(),n,complete,calls.size(),(double)n/complete,(double)n/calls.size());
            }
        }
        m.put("filter",filter);
        m.put("markers_sha256",markerFile.sha256());
        m.put("selected",selected.size());
        m.put("cells",calls.size());
        m.put("complete",complete);
        m.put("profiles",profiles.size());
        w.add("Supplied calls only. Confirm the threshold interpretation and visual review flags. Matching presence patterns do not establish a shared lineage.");
        if (selected.isEmpty()) w.add("No marker passed. Review marker annotations and thresholds.");
        else if (complete!=calls.size()) w.add((calls.size()-complete)+" cells omitted due to missing calls on selected markers. Compare denominators.");
    }
}
