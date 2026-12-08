/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.*;
import jdistlib.Normal;
import static org.jlinalg.cli.VariantScoreAnalysis.*;
import static org.jlinalg.cli.FollowupSupport.*;

final class VariantScoreBenchmarks {
    private VariantScoreBenchmarks() {}
    record Observation(int label,double score) {}
    static String field(CSVRecord row,String name) throws IOException {
        String value=row.get(name);
        if(value.isBlank()) throw new IOException("Missing "+name+" at row "+row.getRecordNumber());
        return value;
    }
    static void check(CSVRecord row) throws IOException {
        if(!row.isConsistent()) throw new IOException("Ragged TSV at data row "+row.getRecordNumber());
    }
    static void benchmark(Path input,Path work,Map<String,String> o,List<String> warnings,boolean includeCappedPrecision) throws IOException {
        String x=required(o,"score"),y=required(o,"label"),unit=o.get("unit"),group=o.get("group");
        String direction=o.getOrDefault("direction","higher");
        if(!Set.of("higher","lower").contains(direction)) throw new IOException("--direction must be higher or lower");
        boolean higher=direction.equals("higher");
        Integer cap=o.containsKey("max-positives")?integer(o,"max-positives",1,1,Integer.MAX_VALUE):null;
        Set<String> cols=new HashSet<>(List.of(x,y));
        if(unit!=null) cols.add(unit);
        if(group!=null) cols.add(group);
        Map<String,Map<String,Observation>> groups=new LinkedHashMap<>();
        int missing=0;
        try (var tab=IntogenTables.open(input,cols)) {
            for(var row:tab) {
                check(row);
                int label=switch(field(row,y)) { case "0" -> 0; case "1" -> 1; default -> throw new IOException("Require binary 0/1 labels at row "+row.getRecordNumber()); };
                String id=unit==null?Long.toString(row.getRecordNumber()):field(row,unit);
                var entries=groups.computeIfAbsent(group==null?"all":field(row,group),k->new LinkedHashMap<>());
                double value=score(row.get(x));
                if(Double.isNaN(value)) missing++;
                Observation previous=entries.get(id);
                if(previous!=null) {
                    if(previous.label()!=label) throw new IOException("Conflicting outcome for unit "+id+" within the same group");
                    if(Double.isNaN(value)||(!Double.isNaN(previous.score())&&(higher?previous.score()>=value:previous.score()<=value))) continue;
                }
                entries.put(id,new Observation(label,value));
            }
        }
        if(groups.isEmpty()) throw new IOException("No observations");
        if(missing>0) warnings.add("Found "+missing+" missing input scores. The summaries report how many units have no finite score.");
        var columns=new ArrayList<>(List.of("group","units","missing_units","positives","negatives","average_precision","roc_auc","max_positives","capped_average_precision"));
        if(includeCappedPrecision) columns.add("capped_precision_average_precision");
        try(var summary=output(work,"metrics.tsv",columns.toArray(String[]::new));
            var curve=output(work,"precision-recall.tsv","group","threshold","true_positives","false_positives","precision","recall")) {
            for(var entry:groups.entrySet()) {
                var entries=entry.getValue();
                Comparator<Observation> order=Comparator.comparingDouble(Observation::score);
                var sorted=entries.values().stream().filter(v->!Double.isNaN(v.score())).sorted(higher?order.reversed():order).toList();
                int positives=(int)sorted.stream().filter(v->v.label()==1).count(),negatives=sorted.size()-positives;
                if(cap!=null&&cap>positives) throw new IOException("--max-positives exceeds the scored positives in group "+entry.getKey());
                double ap=0,capped=0,cappedPrecisionArea=0,concordance=0; int tp=0,fp=0;
                int target=cap==null?positives:cap;
                for(int i=0;i<sorted.size();) {
                    int j=i,pos=0;
                    double threshold=sorted.get(i).score();
                    while(j<sorted.size()&&sorted.get(j).score()==threshold) pos+=sorted.get(j++).label();
                    int neg=j-i-pos,previous=tp;
                    tp+=pos;fp+=neg;
                    double precision=(double)tp/j;
                    ap+=pos*precision;
                    int retainedPositives=Math.min(tp,target);
                    int increase=Math.max(0,retainedPositives-previous);
                    capped+=increase*precision;
                    if(increase>0 && includeCappedPrecision) {
                        // P103 retains all false positives tied at the boundary, but caps true positives.
                        cappedPrecisionArea+=increase*((double)retainedPositives/(retainedPositives+fp));
                    }
                    concordance+=((double)previous+pos*0.5)*neg;
                    curve.printRecord(entry.getKey(),threshold,tp,fp,precision,positives==0?"":(double)tp/positives);
                    i=j;
                }
                if(positives==0||negatives==0) warnings.add("Group "+entry.getKey()+" has an empty outcome class; undefined metrics are blank.");
                var metrics=new ArrayList<Object>(List.of(entry.getKey(),entries.size(),entries.size()-sorted.size(),positives,negatives,
                        positives==0?"":ap/positives,positives==0||negatives==0?"":concordance/((double)positives*negatives),
                        cap==null?"":cap,cap==null?"":capped/cap));
                if(includeCappedPrecision) metrics.add(cap==null?"":cappedPrecisionArea/cap);
                summary.printRecord(metrics.toArray());
            }
        }
    }
    record Odds(String model,long a,long b,long c,long d,double logOR,double se) {}
    private static long count(CSVRecord row,String name) throws IOException {
        long n=Long.parseLong(field(row,name));
        if(n<0) throw new IOException("Negative cell "+name+" at row "+row.getRecordNumber());
        return n;
    }
    static void odds(Path input,Path work,List<String> warnings) throws IOException {
        Map<String,Map<String,Odds>> groups=new LinkedHashMap<>();
        try(var tab=IntogenTables.open(input,List.of("phenotype","model","a","b","c","d"))) {
            for(var row:tab) {
                check(row);
                String trait=field(row,"phenotype"),model=field(row,"model");
                long a=count(row,"a"),b=count(row,"b"),c=count(row,"c"),d=count(row,"d");
                double logOR=Math.log(a)+Math.log(d)-Math.log(b)-Math.log(c);
                double se=Math.sqrt(1d/a+1d/b+1d/c+1d/d);
                if(!Double.isFinite(se)) warnings.add("Zero contingency cell for "+trait+" / "+model+". Its log-Wald comparison is undefined.");
                Odds v=new Odds(model,a,b,c,d,logOR,se);
                if(groups.computeIfAbsent(trait,k->new LinkedHashMap<>()).putIfAbsent(model,v)!=null)
                    throw new IOException("Duplicate model "+model+" for "+trait);
            }
        }
        if(groups.isEmpty()) throw new IOException("No 2 by 2 tables");
        try(var summary=output(work,"odds.tsv","phenotype","model","a","b","c","d","odds_ratio","log_odds_ratio","log_standard_error","wald_lower_95","wald_upper_95");
            var pairs=output(work,"pairwise.tsv","phenotype","model1","model2","z","published_form_p","upper_tail_p")) {
            for(var entry:groups.entrySet()) {
                for(Odds a:entry.getValue().values()) {
                    boolean ok=Double.isFinite(a.se());
                    summary.printRecord(entry.getKey(),a.model(),a.a(),a.b(),a.c(),a.d(),
                            ok?Math.exp(a.logOR()):"",ok?a.logOR():"",ok?a.se():"",
                            ok?Math.exp(a.logOR()-1.959963984540054*a.se()):"",ok?Math.exp(a.logOR()+1.959963984540054*a.se()):"");
                    for(Odds b:entry.getValue().values()) {
                        if(!ok||!Double.isFinite(b.se())) {
                            pairs.printRecord(entry.getKey(),a.model(),b.model(),"","","");
                            continue;
                        }
                        double z=(a.logOR()-b.logOR())/Math.hypot(a.se(),b.se());
                        double p=2*(1-Normal.cumulative(Math.abs(z),0,1,true,false));
                        double stable=2*Normal.cumulative(Math.abs(z),0,1,false,false);
                        pairs.printRecord(entry.getKey(),a.model(),b.model(),z,p,stable);
                    }
                }
            }
        }
    }
}
