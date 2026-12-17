/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.cli.GwasE2gMetrics.GWAS;
import static org.jlinalg.cli.GwasE2gMetrics.COMMON;
import static org.jlinalg.cli.GwasE2gMetrics.ALL;
import static org.jlinalg.cli.GwasE2gMetrics.BACKGROUND;

/** Retrospective P153 human benchmark arithmetic on supplied tables only. */
final class StareCli {
    private StareCli() {}

    private static final String HELP="""
            stare distance --input pairs.tsv[.gz] --out NEW
            stare contact --input weights.tsv[.gz] --out NEW
            stare benchmark --input aggregates.tsv[.gz] --out NEW
              distance and contact review the gABC arithmetic for supplied P153 pair sets.
              Use opaque stratum_id, left_id, right_id, site_id, count, and distance or contact.
              benchmark reviews reported recall and enrichment from human GWAS count tables.
              No interval processing, generation of pairs or ranking. See docs/literature/stare.md.
              SKIP3 missing input. FAIL2 invalid records, incomplete sites or duplicate rows.
            """;

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (args.length==0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op=args[0];
            check(Set.of("distance","contact","benchmark").contains(op),"Choose distance, contact or benchmark");
            var opt=FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),Set.of("input","out"));
            return VariantScoreAnalysis.execute("stare",op,opt,out,err,(dir,m,w)->{
                Pin pin=input(opt,"input");
                m.put("input_sha256",pin.sha256());
                m.put("study","P153");
                m.put("version_stare","1.0.4");
                var summary=new LinkedHashMap<String,Integer>();
                summary.put("rows",0);
                if (op.equals("benchmark")) {
                    benchmark(pin.path(),dir,summary,w);
                } else {
                    if (op.equals("distance")) m.put("distance_floor",5000);
                    pairs(op,pin.path(),dir,summary,w);
                }
                check(summary.get("rows")>0,"Supply at least one data row");
                try (var audit=output(dir,"summary.tsv","metric","count")) {
                    for (var e:summary.entrySet()) audit.printRecord(e.getKey(),e.getValue());
                }
                pin.check();
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See stare --help.");
            return 2;
        }
    }

    private static void check(boolean ok,String message) {
        if (!ok) throw new IllegalArgumentException(message);
    }

    private static void add(Map<String,Integer> counts,String key,boolean hit) {
        counts.merge(key,hit ? 1 : 0,Math::addExact);
    }

    private static String id(CSVRecord row,String key) throws IOException {
        String value=field(row,key);
        check(!value.equals("NA") && !value.equals(".") && value.equals(value.strip()),
                "Supply nonmissing "+key+" at row "+row.getRecordNumber());
        return value;
    }

    private static int integer(CSVRecord row,String key) throws IOException {
        String value=field(row,key);
        try {
            int n=Integer.parseInt(value);
            if (n>=0) return n;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected nonnegative integer for "+key+" at row "+row.getRecordNumber());
    }

    private static double valid(double value) {
        check(Double.isFinite(value),"Weight overflow. Check units and magnitudes");
        return value;
    }

    private record Group(String stratum,String id) {}
    private record Key(Group left,Group right) {}
    private record Measurement(int distance,double contact) {}

    private static final class Left {
        final int count;
        double totalContact;
        Left(int count) { this.count=count; }
    }

    private static final class Right {
        Set<String> sites;
        double totalProduct, maxMeanContact;
    }

    private static final class Pair {
        final Left left;
        final Right right;
        final Map<String,Measurement> observations=new LinkedHashMap<>();
        double meanContact,meanActivity,meanDistance,product;

        Pair(Left left,Right right) {
            this.left=left;
            this.right=right;
        }

        void accumulate(boolean distance) {
            if (right.sites==null) right.sites=observations.keySet();
            check(right.sites.equals(observations.keySet()),"Inconsistent site IDs for a right group. Supply all sites per pair");
            double sumContact=0,sumActivity=0,sumDistance=0;
            int minDistance=Integer.MAX_VALUE;
            for (var obs:observations.values()) {
                minDistance=Math.min(minDistance,obs.distance);
                sumDistance+=obs.distance;
                sumContact+=obs.contact;
                if (obs.contact==0 || left.count==0) continue;
                // STARE v1.0.4 parses its count with stof, then uses double arithmetic.
                double activity=(double)(float)left.count*(obs.contact/left.totalContact);
                double term=valid(activity*obs.contact);
                check(term>0,"Weight underflow. Check contact magnitudes");
                sumActivity+=activity;
                product=valid(product+term);
                right.totalProduct=valid(right.totalProduct+term);
            }
            if (distance)
                check(minDistance<=5_000_000,"Pair outside the P153 window. Check supplied membership and distance units");
            meanContact=sumContact/observations.size();
            meanActivity=sumActivity/observations.size();
            meanDistance=sumDistance/observations.size();
            right.maxMeanContact=Math.max(right.maxMeanContact,meanContact);
        }
    }

    private static void pairs(String op,Path path,Path dir,Map<String,Integer> summary,List<String> warnings)
            throws IOException {
        boolean distance=op.equals("distance");
        var lefts=new HashMap<Group,Left>();
        var rights=new HashMap<Group,Right>();
        var pairs=new LinkedHashMap<Key,Pair>();
        var strata=new HashSet<String>();
        try (var table=open(path,"stratum_id","left_id","right_id","site_id","count",op)) {
            for (var r:table) {
                String stratum=id(r,"stratum_id");
                strata.add(stratum);
                var leftGroup=new Group(stratum,id(r,"left_id"));
                var rightGroup=new Group(stratum,id(r,"right_id"));
                String site=id(r,"site_id");
                int count=integer(r,"count");
                int d=distance ? integer(r,"distance") : 0;
                double c=distance ? 1.0/Math.max(5000,d) : number(field(r,"contact"),"contact");
                check(c>=0,"Contact must be nonnegative at row "+r.getRecordNumber());
                Left l=lefts.computeIfAbsent(leftGroup,k->new Left(count));
                Right g=rights.computeIfAbsent(rightGroup,k->new Right());
                check(l.count==count,"Inconsistent counts for a left group at row "+r.getRecordNumber());
                Pair pair=pairs.computeIfAbsent(new Key(leftGroup,rightGroup),k->new Pair(l,g));
                check(pair.observations.putIfAbsent(site,new Measurement(d,c))==null,
                        "Duplicate pair and site at row "+r.getRecordNumber());
                l.totalContact=valid(l.totalContact+c);
                add(summary,"rows",true);
            }
        }
        summary.put("strata",strata.size());
        summary.put("left_groups",lefts.size());
        summary.put("right_groups",rights.size());
        summary.put("pairs",pairs.size());
        for (var pair:pairs.values()) pair.accumulate(distance);
        for (var left:lefts.values()) {
            add(summary,"zero_contact_groups",left.totalContact==0);
            add(summary,"rounded_counts",(double)(float)left.count!=left.count);
        }
        for (var right:rights.values()) add(summary,"zero_denominator_groups",right.totalProduct==0);
        try (var result=output(dir,op+".tsv","stratum_id","left_id","right_id","count","sites","mean_distance",
                "mean_contact","scaled_contact","adapted_activity","left_total_contact","product","right_total_product",
                "gABC","status")) {
            for (var item:pairs.entrySet()) {
                Key key=item.getKey();
                Pair pair=item.getValue();
                double max=pair.right.maxMeanContact;
                double scaled=max==0 ? 0 : 100*(pair.meanContact/max);
                double denominator=pair.right.totalProduct;
                boolean defined=denominator>0;
                double score=defined ? pair.product/denominator : 0;
                check(pair.product==0 || score>0,"Score underflow. Check contact magnitudes");
                String status=!defined ? "zero_denominator" : pair.product==0 ? "zero_activity" : "included";
                add(summary,"included",status.equals("included"));
                result.printRecord(key.left.stratum,key.left.id,key.right.id,pair.left.count,pair.observations.size(),
                        distance ? pair.meanDistance : "NA",pair.meanContact,scaled,pair.meanActivity,
                        pair.left.totalContact,pair.product,denominator,defined ? score : "NA",status);
            }
        }
        if (summary.getOrDefault("included",0)<pairs.size())
            warnings.add("Some pairs had no activity or denominator. Check counts and contacts. Only included rows correspond to the study's zero-cutoff output.");
        if (summary.getOrDefault("rounded_counts",0)>0)
            warnings.add("Some counts lose precision in the upstream single-precision conversion. Check rounded_counts in summary.tsv.");
    }

    private static void benchmark(Path path,Path dir,Map<String,Integer> summary,List<String> warnings)
            throws IOException {
        var seen=new HashSet<String>();
        var metrics=List.of("recall","enrichment","SE_log_enr","CI_enr_low","CI_enr_high",
                "recall_adjust","SE_recall","CI_recall_low","CI_recall_high");
        var header=new ArrayList<>(List.of("id"));
        header.addAll(metrics);
        header.addAll(List.of("delta_recall","delta_enrichment","status"));
        double z=jdistlib.Normal.quantile(0.975,0,1,true,false);
        try (var table=open(path,"id",GWAS,ALL,COMMON,BACKGROUND,"recall","enrichment");
             var result=output(dir,"benchmark.tsv",header.toArray(String[]::new))) {
            for (var r:table) {
                String key=id(r,"id");
                check(seen.add(key),"Duplicate id at row "+r.getRecordNumber());
                int hits=integer(r,GWAS),total=integer(r,ALL),common=integer(r,COMMON),background=integer(r,BACKGROUND);
                check(hits>0 && common>0 && hits<=total && common<=background,
                        "Supply positive overlaps within their totals at row "+r.getRecordNumber());
                double recall=number(field(r,"recall"),"recall");
                double enrichment=number(field(r,"enrichment"),"enrichment");
                check(recall>=0 && recall<=1 && enrichment>=0,"Invalid reported statistics at row "+r.getRecordNumber());
                var stats=new HashMap<String,String>();
                GwasE2gMetrics.overlap(stats,hits,total,common,background,z);
                double dr=Double.parseDouble(stats.get("recall"))-recall;
                double de=Double.parseDouble(stats.get("enrichment"))-enrichment;
                boolean ok=Math.abs(dr)<=1e-10 && Math.abs(de)<=1e-10;
                add(summary,"rows",true);
                add(summary,"matched",ok);
                var values=new ArrayList<Object>();
                values.add(key);
                for (var metric:metrics) values.add(stats.get(metric));
                values.add(dr);
                values.add(de);
                values.add(ok ? "matched" : "different");
                result.printRecord(values.toArray());
            }
        }
        if (summary.get("rows")>summary.getOrDefault("matched",0))
            warnings.add("Reported and calculated statistics differ by more than 1e-10. Check the source tables, thresholds and group denominators.");
    }
}
