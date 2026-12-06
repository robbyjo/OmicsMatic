/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;

final class GisticAnalysis {
    private GisticAnalysis() {}
    private static String str(Object x) {return x.toString();}
    private static final class Group {
        final String peak,section;
        final LinkedHashMap<String,String> values=new LinkedHashMap<>();
        Group(String p,String s) {peak=p;section=s;}
        void output(Writer summary,Writer matrix,List<String> samples) throws IOException {
            int n=0,zero=0,low=0,high=0;
            double sum=0,min=Double.POSITIVE_INFINITY,max=Double.NEGATIVE_INFINITY;
            for(String raw:values.values()) {
                if(GisticTable.missing(raw)) continue;
                double x=FollowupSupport.finite(raw,"copy change"); n++;
                if(x==0) zero++;
                if(x==1) low++;
                if(x==2) high++;
                sum+=x; min=Math.min(min,x);max=Math.max(max,x);
            }
            boolean threshold=section.equals("thresholded");
            FollowupSupport.row(summary,new String[]{peak,section,str(values.size()),str(n),str(values.size()-n),str(zero),
                    threshold?str(low):"",threshold?str(high):"",str(n-zero),n==0?"":str((double)(n-zero)/n),
                    n==0?"":str(sum/n),GisticTable.text(min),GisticTable.text(max)});
            if(!threshold) return;
            if(samples.isEmpty()) {
                samples.addAll(values.keySet());
                var cols=new ArrayList<>(samples); cols.add(0,"peak_id"); FollowupSupport.row(matrix,cols.toArray(String[]::new));
            } else if(!values.keySet().equals(new HashSet<>(samples))) throw new IOException("Thresholded peak has different samples: "+peak);
            List<String> row=new ArrayList<>(); row.add(peak);
            for(String sample:samples) row.add(values.get(sample));
            FollowupSupport.row(matrix,row.toArray(String[]::new));
        }
    }
    static void samples(Path out) throws IOException {
        Path input=out.resolve("sample-values.tsv");
        try(var in=new GisticTable(input,"peak_id","section","sample","value");
            var summary=Files.newBufferedWriter(out.resolve("cohort-summary.tsv"));
            var matrix=Files.newBufferedWriter(out.resolve("thresholded-matrix.tsv"))) {
            summary.write("peak_id\tsection\tn_total\tn_called\tn_missing\tn_zero\tn_low\tn_high\tn_nonzero\tnonzero_fraction\tmean\tmin\tmax\n");
            List<String> samples=new ArrayList<>(); Group group=null;
            while(in.next()) {
                String peak=in.get("peak_id"),section=in.get("section");
                if(group==null || !peak.equals(group.peak) || !section.equals(group.section)) {
                    if(group!=null) group.output(summary,matrix,samples);
                    group=new Group(peak,section);
                }
                if(group.values.putIfAbsent(in.get("sample"),in.get("value"))!=null) throw new IOException("Duplicate sample at "+peak);
            }
            if(group!=null) group.output(summary,matrix,samples);
            if(samples.isEmpty()) matrix.write("peak_id\n");
        }
    }
    static BigDecimal probability(String raw) throws IOException {
        BigDecimal p=new BigDecimal(raw);
        if(p.signum()<0 || p.compareTo(BigDecimal.ONE)>0) throw new IOException("Probability outside [0,1]: "+raw);
        return p;
    }
    private static String significant(String raw,BigDecimal cutoff) throws IOException {
        return GisticTable.missing(raw)?"":str(probability(raw).compareTo(cutoff)<0);
    }
    static void arms(Path out,String cutoffText) throws IOException {
        BigDecimal cutoff=probability(cutoffText);
        try(var in=new GisticTable(out.resolve("arms.tsv"),"arm","amp_q_value","del_q_value");
            var rows=Files.newBufferedWriter(out.resolve("arm-significance.tsv"))) {
            rows.write("arm\tamp_significant\tdel_significant\n");
            int n=0,a=0,d=0,both=0,ca=0,cd=0;
            while(in.next()) {
                String amp=significant(in.get("amp_q_value"),cutoff),del=significant(in.get("del_q_value"),cutoff);
                FollowupSupport.row(rows,new String[]{in.get("arm"),amp,del});
                n++; if(!amp.isEmpty())ca++; if(!del.isEmpty())cd++;
                if(amp.equals("true"))a++; if(del.equals("true"))d++;
                if(amp.equals("true") && del.equals("true"))both++;
            }
            Files.writeString(out.resolve("arm-summary.tsv"),"q_cutoff\tn_arms\tn_amp_tested\tn_del_tested\tn_amp\tn_del\tn_both\tn_either\n"+
                    String.join("\t",cutoffText,str(n),str(ca),str(cd),str(a),str(d),str(both),str(a+d-both))+"\n");
        }
    }
    static void partial(Path file,Path out) throws IOException {
        try(var in=new GisticResults.Input(file);var matrix=Files.newBufferedWriter(out.resolve("thresholded-matrix.tsv"));
            var summary=Files.newBufferedWriter(out.resolve("partial-matrix-summary.tsv"))) {
            String[] h=in.required(); int first=6;
            if(h.length<=first || !Arrays.asList(h).subList(0,first).equals(List.of("total","Descriptor","chrom","start","end","gap")))
                throw in.error("Expected the study extract total, Descriptor, chrom, start, end, gap, then sample columns.");
            List<String> samples=Arrays.asList(h).subList(first,h.length);
            if(samples.contains("") || new HashSet<>(samples).size()!=samples.size()) throw in.error("Duplicate or empty sample name.");
            var header=new ArrayList<>(samples); header.add(0,"peak_id"); FollowupSupport.row(matrix,header.toArray(String[]::new));
            summary.write("descriptor\tchromosome\tstart\tend\tgap\tsource_total\tn_visible\tn_called\tn_missing\tn_high\n");
            Set<String> descriptors=new HashSet<>();
            for(String[] v;(v=in.next())!=null;) {
                if(v.length!=h.length || v[1].isBlank() || !descriptors.add(v[1])) throw in.error("Malformed matrix row or duplicate descriptor.");
                int n=0,high=0; int total=Integer.parseInt(v[0]); long start=Long.parseLong(v[3]),end=Long.parseLong(v[4]);
                if(total<0 || start<=0 || end<start || Long.parseLong(v[5])!=end-start) throw in.error("Invalid source total, coordinates or end-minus-start gap.");
                List<String> calls=new ArrayList<>();calls.add(v[1]);
                for(int k=first;k<v.length;k++) {
                    String x=v[k]; calls.add(x);
                    if(GisticTable.missing(x)) continue;
                    if(!Set.of("0","1","2").contains(x)) throw in.error("Expected threshold call 0, 1, 2 or missing.");
                    n++;if(x.equals("2"))high++;
                }
                FollowupSupport.row(matrix,calls.toArray(String[]::new));
                FollowupSupport.row(summary,new String[]{v[1],v[2],v[3],v[4],v[5],v[0],str(samples.size()),str(n),str(samples.size()-n),str(high)});
            }
        }
    }
}
