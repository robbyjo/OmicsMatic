/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import jdistlib.ChiSquare;
import jdistlib.Normal;
import jdistlib.Wilcoxon;
import jdistlib.util.Utilities;
import org.jlinalg.genetics.ScdrsScores;
import static org.jlinalg.cli.CibersortxNative.row;
import static org.jlinalg.cli.CibersortxNativeFractions.*;

final class CibersortxNativeRanks {
    private CibersortxNativeRanks() {}
    private record Contrast(String first, String second, String alternative) {}
    private record Test(double w,double p,String method) {}
    private record Result(String cell,Contrast contrast,int firstN,int secondN,Test test) {}

    static void contrasts(Path file, Set<String> groups, Map<String,List<Mixture>> retained,
                          List<String> cells, String adjustBy, Path out) throws IOException {
        DelimitedData table=DelimitedData.read(file);
        int first=table.column("first"), second=table.column("second"), alternative=table.column("alternative");
        var tests=new ArrayList<Contrast>();
        var seen=new HashSet<Contrast>();
        for(String[] row:table.rows()) {
            var c=new Contrast(row[first],row[second],row[alternative]);
            if(!groups.contains(c.first) || !groups.contains(c.second) || c.first.equals(c.second))
                throw new IOException("Contrast requires two distinct supplied groups: "+c);
            if(!Set.of("less","greater","two.sided").contains(c.alternative) || !seen.add(c))
                throw new IOException("Invalid alternative or duplicate contrast: "+c);
            tests.add(c);
        }
        var rows=new ArrayList<Result>();
        Map<Object,List<Integer>> families=new java.util.LinkedHashMap<>();
        for(int j=0;j<cells.size();j++) for(var contrast:tests) {
            double[] a=values(retained.getOrDefault(contrast.first,List.of()),j);
            double[] b=values(retained.getOrDefault(contrast.second,List.of()),j);
            var test=wilcoxon(a,b,contrast.alternative);
            if(Double.isFinite(test.p)) {
                Object family=adjustBy.equals("cell-type")?cells.get(j):contrast;
                families.computeIfAbsent(family,k->new ArrayList<>()).add(rows.size());
            }
            rows.add(new Result(cells.get(j),contrast,a.length,b.length,test));
        }
        double[] q=new double[rows.size()];
        Arrays.fill(q,Double.NaN);
        for(var indices:families.values()) {
            double[] p=indices.stream().mapToDouble(i->rows.get(i).test.p).toArray();
            double[] adjusted=ScdrsScores.benjaminiHochberg(p);
            for(int i=0;i<indices.size();i++) q[indices.get(i)]=adjusted[i];
        }
        try(var writer=Files.newBufferedWriter(out.resolve("contrasts.tsv"))) {
            row(writer,"cell_type","first","second","alternative","n_first","n_second","W","p_value","q_bh","bh_family","method");
            for(int i=0;i<rows.size();i++) {
                var r=rows.get(i);
                row(writer,r.cell,r.contrast.first,r.contrast.second,r.contrast.alternative,r.firstN,r.secondN,
                        number(r.test.w),number(r.test.p),number(q[i]),adjustBy,r.test.method);
            }
        }
    }

    private static Test wilcoxon(double[] a,double[] b,String alternative) {
        int m=a.length,n=b.length;
        if(m==0||n==0) return new Test(Double.NaN,Double.NaN,"empty_group");
        double[] all=Arrays.copyOf(a,m+n);
        System.arraycopy(b,0,all,m,n);
        double[] ranks=Utilities.rank(all);
        double ties=tieTerm(ranks);
        double w=Arrays.stream(ranks,0,m).sum()-m*(m+1.0)/2;
        double center=w-(double)m*n/2;
        if(ties==0 && m<50 && n<50) {
            var dist=new Wilcoxon(m,n);
            double low=dist.cumulative(w,true,false),high=dist.cumulative(w-1,false,false);
            double p=switch(alternative) {
                case "less" -> low;
                case "greater" -> high;
                default -> Math.min(1,2*Math.min(low,high));
            };
            return new Test(w,p,"exact_untied");
        }
        double total=(double)m+n;
        double sigma=Math.sqrt((double)m*n/12*(total+1-ties/(total*(total-1))));
        double correction=switch(alternative) {
            case "less" -> -0.5;
            case "greater" -> 0.5;
            default -> 0.5*Math.signum(center);
        };
        double z=(center-correction)/sigma;
        double p=switch(alternative) {
            case "less" -> Normal.cumulative(z,0,1,true,false);
            case "greater" -> Normal.cumulative(z,0,1,false,false);
            default -> 2*Normal.cumulative(-Math.abs(z),0,1,true,false);
        };
        return new Test(w,p,"asymptotic_tie_corrected_continuity");
    }

    private static double tieTerm(double[] ranks) {
        Map<Double,Integer> counts=new HashMap<>();
        for(double rank:ranks) counts.merge(rank,1,Integer::sum);
        double term=0;
        for(double size:counts.values()) term+=size*(size-1)*(size+1);
        return term;
    }

    static void omnibus(Map<String,List<Mixture>> groups,List<String> cells,Path out) throws IOException {
        try(var writer=Files.newBufferedWriter(out.resolve("omnibus.tsv"))) {
            row(writer,"cell_type","nonempty_groups","n","chi_squared","df","p_value");
            for(int j=0;j<cells.size();j++) {
                List<double[]> v=new ArrayList<>();
                for(var group:groups.values()) {
                    double[] entries=values(group,j);
                    if(entries.length>0) v.add(entries);
                }
                double[] all=v.stream().flatMapToDouble(Arrays::stream).toArray();
                double h=Double.NaN, p=Double.NaN;
                if(v.size()>1) {
                    double[] ranks=Utilities.rank(all);
                    double n=all.length, meanRank=(n+1)/2, sumSquares=0;
                    int at=0;
                    for(double[] g:v) {
                        double groupMean=Arrays.stream(ranks,at,at+g.length).average().orElseThrow();
                        sumSquares+=g.length*Math.pow(groupMean-meanRank,2);
                        at+=g.length;
                    }
                    double adjustment=1-tieTerm(ranks)/(n*(n-1)*(n+1));
                    if(adjustment>0) {
                        h=12*sumSquares/(n*(n+1)*adjustment);
                        p=ChiSquare.cumulative(h,v.size()-1,false,false);
                    }
                }
                row(writer,cells.get(j),v.size(),all.length,number(h),v.isEmpty()?"NA":v.size()-1,number(p));
            }
        }
    }
}
