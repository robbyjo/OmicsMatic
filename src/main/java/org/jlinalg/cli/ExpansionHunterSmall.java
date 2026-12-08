/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.math3.special.Gamma;
import static org.jlinalg.cli.ExpansionHunterCli.*;

final class ExpansionHunterSmall {
    private ExpansionHunterSmall() {}
    record Result(String gt,double refLlr,double altLlr,String refStatus,String altStatus,String filter) {}
    private static double poissonLog(double mean,int n) {
        return n*Math.log(mean)-mean-Gamma.logGamma(n+1.0);
    }
    private static double probabilityLog(double mean,int n) {
        // The release takes the log after evaluating the Poisson probability in double precision.
        return Math.log(Math.exp(poissonLog(mean,n)));
    }
    private static double presence(double depth,int target,int other,double error) {
        double n=(double)target+other;
        double absent=n==0?0:Gamma.logGamma(n+1)-Gamma.logGamma(target+1.0)-Gamma.logGamma(other+1.0)
                               +target*Math.log(error)+other*Math.log1p(-error);
        return (poissonLog(depth,target)-absent)/Math.log(10);
    }
    private static String status(double value,double threshold) {
        if(value< -Math.log10(threshold)) return "Absent";
        if(value>Math.log10(threshold)) return "Present";
        return "Uncertain";
    }
    static Result call(int ploidy,double coverage,double readLength,int ref,int alt,double error,double threshold,
                       double minDepth,int minSpanning,Integer left,Integer right,boolean smn) {
        if((ploidy!=1 && ploidy!=2) || !Double.isFinite(coverage) || coverage<0 || !Double.isFinite(readLength) || readLength<0
            || ref<0 || alt<0 || !(error>0 && error<1) || !(threshold>=0 && Double.isFinite(threshold))
            || !Double.isFinite(minDepth) || minDepth<0 || minSpanning<0)
            throw new IllegalArgumentException("Invalid ploidy, depth, read count or model parameters");
        String gt=ploidy==1?".":"./.";
        if(readLength==0 || coverage<minDepth) return new Result(gt,0,0,"Uncertain","Uncertain","LowDepth");
        if(coverage==0) throw new IllegalArgumentException("The allele-presence model requires positive depth when the coverage filter is disabled");
        double hapDepth=coverage/ploidy;
        if(ref!=0 || alt!=0) {
            String[] calls=ploidy==1?new String[]{"0","1"}:new String[]{"0/0","0/1","1/1"};
            double best=-Double.MAX_VALUE;
            for(int i=0;i<calls.length;i++) {
                double refMean=i==0?2*hapDepth:i==calls.length-1?.05:hapDepth;
                double altMean=i==0?.05:i==calls.length-1?2*hapDepth:hapDepth;
                double score=probabilityLog(refMean,ref)+probabilityLog(altMean,alt);
                if(!Double.isFinite(score)) score=-Double.MAX_VALUE;
                if(i==0 || score>best) {best=score;gt=calls[i];}
            }
        }
        double lr=presence(hapDepth,ref,alt,error),la=presence(hapDepth,alt,ref,error);
        int min=ploidy==1?minSpanning/2:minSpanning;
        String filter="PASS";
        if(!smn) {
            if(left==null || right==null) filter="UNASSESSED_BREAKPOINTS";
            else if(left<min || right<min) filter="LowDepth";
        }
        return new Result(gt,lr,la,status(lr,threshold),status(la,threshold),filter);
    }
    private static String get(List<String> h,String[] r,String key,String def) {
        int i=h.indexOf(key);
        return i<0 || r[i].equals(".") || r[i].isEmpty()?def:r[i];
    }
    private static Integer optionalCount(String s,String key) throws IOException {
        return s==null?null:Math.toIntExact(count(s,key));
    }
    static void run(Map<String,String> opt,Path work,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path file=input(opt,"input",manifest);long n=0,unassessed=0,noCall=0;
        try(var in=FollowupSupport.textReader(file);var out=Files.newBufferedWriter(work.resolve("results.tsv"))) {
            var h=header(in.readLine(),"ploidy","coverage","read_length","ref_reads","alt_reads");
            List<String> added=List.of("computed_gt","ref_log10_lr","alt_log10_lr","ref_status","alt_status","computed_filter");
            if(!Collections.disjoint(h,added)) throw new IOException("Input already has an output column");
            out.write(String.join("\t",h)+"\t"+String.join("\t",added)+"\n");
            for(String line;(line=in.readLine())!=null;) {
                String[] r=line.split("\t",-1);
                if(r.length!=h.size()) throw new IOException("Incorrect TSV width at row "+(n+1));
                Result result=call(Integer.parseInt(r[h.indexOf("ploidy")]),Double.parseDouble(r[h.indexOf("coverage")]),
                    Double.parseDouble(r[h.indexOf("read_length")]),Math.toIntExact(count(r[h.indexOf("ref_reads")],"ref_reads")),
                    Math.toIntExact(count(r[h.indexOf("alt_reads")],"alt_reads")),Double.parseDouble(get(h,r,"error_rate","0.02")),
                    Double.parseDouble(get(h,r,"lr_threshold","10000")),Double.parseDouble(get(h,r,"min_coverage","10")),
                    Integer.parseInt(get(h,r,"min_spanning","5")),optionalCount(get(h,r,"left_spanning",null),"left_spanning"),
                    optionalCount(get(h,r,"right_spanning",null),"right_spanning"),"SMN".equals(get(h,r,"subtype",".")));
                out.write(line+"\t");write(out,result.gt,result.refLlr,result.altLlr,result.refStatus,result.altStatus,result.filter);
                n++;if(result.gt.contains("."))noCall++;if(result.filter.equals("UNASSESSED_BREAKPOINTS"))unassessed++;
            }
        }
        if(unassessed>0) warnings.add("WARNING. "+unassessed+" rows lack counts spanning both graph breakpoints. Supply left_spanning and right_spanning to assess the source filter. Genotype and allele-presence estimates are retained.");
        if(n==0 || noCall>0) warnings.add("WARNING. "+noCall+" no-calls among "+n+" observations. Inspect coverage and read evidence.");
        Files.writeString(work.resolve("summary.tsv"),"rows\tno_calls\tbreakpoint_filter_unassessed\n"+n+"\t"+noCall+"\t"+unassessed+"\n");
    }
}
