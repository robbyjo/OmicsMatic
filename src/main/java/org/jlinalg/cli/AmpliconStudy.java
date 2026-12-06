/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.apache.commons.math3.special.Erf;

final class AmpliconStudy {
    private AmpliconStudy() {}
    private record Endpoint(long position,String tumor) {}
    private static int[] header(String line,String... keys) throws IOException {
        if(line==null) throw new IOException("Empty input table");
        var names=Arrays.asList(line.split("\t",-1));
        int[] columns=new int[keys.length];
        for(int i=0;i<keys.length;i++) {
            columns[i]=names.indexOf(keys[i]);
            if(columns[i]<0 || names.lastIndexOf(keys[i])!=columns[i])
                throw new IOException("Missing or repeated column "+keys[i]);
        }
        return columns;
    }
    private static String[] fields(String line,int[] columns) throws IOException {
        String[] all=line.split("\t",-1), result=new String[columns.length];
        for(int i=0;i<columns.length;i++) {
            if(columns[i]>=all.length) throw new IOException("Short table row");
            result[i]=all[columns[i]];
        }
        return result;
    }
    private static boolean missing(String s) {return s.isEmpty() || s.equals("NA");}
    private static void insert(Map<String,List<Endpoint>> map,String chr,String pos,String tumor) {
        if(!missing(chr) && !missing(pos))
            map.computeIfAbsent(chr,k->new ArrayList<>()).add(new Endpoint(Long.parseLong(pos),tumor));
    }
    private static int distinct(Map<String,List<Endpoint>> map,String chr,long start,long end) {
        List<Endpoint> list=map.getOrDefault(chr,List.of());
        int lo=0,hi=list.size();
        while(lo<hi) {
            int mid=lo+(hi-lo)/2;
            if(list.get(mid).position<start) lo=mid+1;else hi=mid;
        }
        var ids=new HashSet<String>();
        for(int i=lo;i<list.size() && list.get(i).position<end;i++) ids.add(list.get(i).tumor);
        return ids.size();
    }
    static Map<String,Object> bins(Map<String,String> opts,Path dest) throws IOException {
        var left=new HashMap<String,List<Endpoint>>();var right=new HashMap<String,List<Endpoint>>();
        long rows=0, tiles=0;
        try(var in=FollowupSupport.textReader(AmpliconArchitectCli.file(opts,"edges"))) {
            int[] columns=header(in.readLine(),"tumor_id","chrom1","pos1","chrom2","pos2");
            for(String line;(line=in.readLine())!=null;) {
                var f=fields(line,columns);
                String tumor=missing(f[0])?"NA":f[0];
                insert(left,f[1],f[2],tumor);insert(right,f[3],f[4],tumor);rows++;
            }
        }
        for(var map:List.of(left,right)) for(var entries:map.values()) entries.sort(Comparator.comparingLong(Endpoint::position));
        try(var in=FollowupSupport.textReader(AmpliconArchitectCli.file(opts,"tiles"));
                var out=Files.newBufferedWriter(dest.resolve("endpoint-bins.tsv"))) {
            int[] columns=header(in.readLine(),"chr","start","end");
            out.write("chr\tstart\tend\tn1\tn2\tn\n");
            for(String line;(line=in.readLine())!=null;) {
                var f=fields(line,columns);
                long start=Long.parseLong(f[1]),end=Long.parseLong(f[2]);
                if(start<0 || end<start || missing(f[0])) throw new IOException("Invalid half-open tile "+Arrays.toString(f));
                int a=distinct(left,f[0],start,end),b=distinct(right,f[0],start,end);
                out.write(f[0]+"\t"+start+"\t"+end+"\t"+a+"\t"+b+"\t"+((long)a+b)+"\n");tiles++;
            }
        }
        return Map.of("paper","P042","endpoint_pairs",rows,"tiles",tiles,"warnings",List.of());
    }
    static Map<String,Object> proportion(Map<String,String> opts,Path dest) throws IOException {
        boolean correct=FollowupSupport.bool(opts,"correct",true);
        long[] n=new long[2],hits=new long[2];String[] names=new String[2];
        try(var in=FollowupSupport.textReader(AmpliconArchitectCli.file(opts,"counts"))) {
            int[] columns=header(in.readLine(),"group","overlap","total");
            for(int i=0;i<2;i++) {
                String line=in.readLine();if(line==null) throw new IOException("Expected two groups");
                var f=fields(line,columns);names[i]=f[0];hits[i]=Long.parseLong(f[1]);n[i]=Long.parseLong(f[2]);
                if(names[i].isBlank() || n[i]<=0 || hits[i]<0 || hits[i]>n[i])
                    throw new IOException("Invalid group, overlap count or total at group "+(i+1));
            }
            if(in.readLine()!=null || names[0].equals(names[1])) throw new IOException("Expected exactly two distinct groups");
        }
        double pooled=(hits[0]+(double)hits[1])/(n[0]+(double)n[1]),delta=hits[0]/(double)n[0]-hits[1]/(double)n[1];
        double inverse=1.0/n[0]+1.0/n[1],yates=correct?Math.min(.5,Math.abs(delta)/inverse):0;
        double diff=Math.max(0,Math.abs(delta)-yates*inverse);
        double chi=diff*diff/(pooled*(1-pooled)*inverse),p=Erf.erfc(Math.sqrt(chi/2));
        var warnings=new ArrayList<String>();
        if(Math.min(n[0],n[1])*Math.min(pooled,1-pooled)<5) warnings.add("An expected cell count is below 5. R prop.test warns that the chi-square approximation may be incorrect.");
        if(!Double.isFinite(p)) warnings.add("The pooled proportion has zero variance. The test statistic and P value are undefined.");
        Files.writeString(dest.resolve("comparison.tsv"),"difference\tcontinuity_correction\tchi_square\tdf\tp_value\n"+delta+"\t"+yates+"\t"+chi+"\t1\t"+p+"\n");
        try(var out=Files.newBufferedWriter(dest.resolve("groups.tsv"))) {
            out.write("group\toverlap\ttotal\tproportion\n");
            for(int i=0;i<2;i++) out.write(names[i]+"\t"+hits[i]+"\t"+n[i]+"\t"+hits[i]/(double)n[i]+"\n");
        }
        return Map.of("paper","P011","test","two-sided two-sample score test for equality of proportions","warnings",warnings);
    }
}
