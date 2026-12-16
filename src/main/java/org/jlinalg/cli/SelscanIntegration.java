/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;

/** Directional extensions of the pooled haplotype partition, with separate population numerators. */
final class SelscanIntegration {
    record Options(double cutoff,int maxGap,int gapScale,int maxExtend,boolean truncate,boolean alt) {}
    record Homo(double first,double second,double pooled) {}
    record Flank(String stop,int end,boolean valid) {}
    record Fit(double first,double second,Flank left,Flank right,String status) {}
    private final SelscanPanel panel;
    private final Options options;
    private final int[] groups, a, b, remap;
    private int groupCount;
    private double area1, area2;

    SelscanIntegration(SelscanPanel panel,Options options) {
        this.panel=panel;
        this.options=options;
        int n=panel.units1+panel.units2;
        groups=new int[n]; a=new int[3*n]; b=new int[3*n]; remap=new int[3*n];
    }

    private double probability(int count,int total) {
        if (options.alt()) {
            double f=(double)count/total;
            return f*f;
        }
        return count<2?0.0:((double)count*(count-1))/((double)total*(total-1));
    }

    private double coreProbability(int[] counts,int total,boolean unphased) {
        int derived=unphased?2:1;
        return probability(counts[derived],total)+probability(counts[0],total)
                +(unphased?probability(counts[1],total):0.0);
    }

    private Homo core(int index,boolean unphased) {
        Arrays.fill(a,0,3,0);
        Arrays.fill(b,0,3,0);
        byte[] symbols=panel.sites.get(index).types();
        for (int h=0;h<groups.length;h++) {
            int symbol=symbols[h];
            groups[h]=symbol;
            if (h<panel.units1) a[symbol]++; else b[symbol]++;
        }
        groupCount=unphased?3:2;
        double p1=coreProbability(a,panel.units1,unphased),p2=coreProbability(b,panel.units2,unphased);
        for (int i=0;i<3;i++) a[i]+=b[i];
        return new Homo(p1,p2,coreProbability(a,groups.length,unphased));
    }

    private Homo extend(int index) {
        int keys=3*groupCount;
        Arrays.fill(a,0,keys,0); Arrays.fill(b,0,keys,0);
        byte[] symbols=panel.sites.get(index).types();
        for (int h=0;h<groups.length;h++) {
            int key=3*groups[h]+symbols[h];
            groups[h]=key;
            if (h<panel.units1) a[key]++; else b[key]++;
        }
        groupCount=0;
        double p1=0,p2=0,pooled=0;
        // Assign dense IDs in the lexicographic order of the extended strings.
        for (int k=0;k<keys;k++) {
            int count=a[k]+b[k];
            if (count==0) continue;
            remap[k]=groupCount++;
            p1+=probability(a[k],panel.units1);
            p2+=probability(b[k],panel.units2);
            pooled+=probability(count,groups.length);
        }
        for (int h=0;h<groups.length;h++) groups[h]=remap[groups[h]];
        return new Homo(p1,p2,pooled);
    }
    private Flank integrate(int focal,int direction,boolean unphased) {
        Homo current=core(focal,unphased);
        int index=focal;
        int limit=options.maxExtend()>0?options.maxExtend():
                panel.sites.get(panel.sites.size()-1).bp()-panel.sites.get(0).bp();
        while (current.pooled()>options.cutoff()) {
            int next=index+direction;
            if (next<0 || next>=panel.sites.size()) return new Flank("edge",index,options.truncate());
            var last=panel.sites.get(index); var site=panel.sites.get(next);
            int gap=Math.abs(site.bp()-last.bp());
            if (gap>options.maxGap()) return new Flank("max_gap",index,false);
            double scale=gap<=options.gapScale()?1.0:options.gapScale()/(double)gap;
            Homo extended=extend(next);
            double halfWidth=0.5*scale*Math.abs(site.map()-last.map());
            area1+=halfWidth*(current.first()+extended.first());
            area2+=halfWidth*(current.second()+extended.second());
            current=extended;
            index=next;
            if (Math.abs(site.bp()-panel.sites.get(focal).bp())>=limit) return new Flank("max_extend",index,true);
        }
        return new Flank("cutoff",index,true);
    }

    Fit fit(int focal,boolean unphased) {
        area1=0; area2=0;
        Flank left=integrate(focal,-1,unphased);
        Flank right=left.valid()?integrate(focal,1,unphased):new Flank("not_evaluated",focal,false);
        String status=!left.valid()?left.stop():!right.valid()?right.stop():
                (area1==0 || area2==0)?"zero_ihh":"reported";
        return new Fit(area1,area2,left,right,status);
    }
}
