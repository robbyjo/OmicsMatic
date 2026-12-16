/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;

final class CcGwasScan {
    private CcGwasScan(){}
    record Marker(String id,int chr,int bp,String ea,String nea,double za,double zb,double sa,double sb,
                  double pa,double pb,double na,double nb) {
        CcGwasModel.Estimate score(CcGwasModel.Weights weight,double rho){
            return weight.apply(za*sa,zb*sb,sa,sb,rho);
        }
    }
    private static final Comparator<Marker> POSITION=Comparator.comparingInt(Marker::chr).thenComparingInt(Marker::bp).thenComparing(Marker::id);
    static void run(Map<String,String> options,Path work,Map<String,Object> manifest,List<String> warnings) throws IOException {
        var params=CcGwasNative.parameters(CcGwasNative.file(options,"parameters"));
        var shared=new ArrayList<Marker>();
        long aOnly=0,bOnly=0,discordant=0,alleles=0,ambiguous=0,flips=0;
        try(var aa=CcGwasInput.open("A",CcGwasNative.file(options,"a"),work);
            var bb=CcGwasInput.open("B",CcGwasNative.file(options,"b"),work)){
            var a=aa.next(); var b=bb.next();
            while(a!=null || b!=null){
                int order=a==null?1:b==null?-1:a.id().compareTo(b.id());
                if(order<0){aOnly++;a=aa.next();continue;}
                if(order>0){bOnly++;b=bb.next();continue;}
                boolean direct=a.ea().equals(b.ea()) && a.nea().equals(b.nea());
                boolean swap=a.ea().equals(b.nea()) && a.nea().equals(b.ea());
                if(a.chr()!=b.chr() || a.bp()!=b.bp()) discordant++;
                else if(!direct && !swap) alleles++;
                else if(ambiguous(a.ea(),a.nea())) ambiguous++;
                else {
                    if(swap) flips++;
                    shared.add(new Marker(a.id(),a.chr(),a.bp(),CcGwasInput.allele(a.ea()),CcGwasInput.allele(a.nea()),
                            a.z(),swap?-b.z():b.z(),Math.sqrt(1/a.n()),Math.sqrt(1/b.n()),a.p(),b.p(),a.n(),b.n()));
                }
                a=aa.next();b=bb.next();
            }
            manifest.put("A_QC",aa.counts); manifest.put("B_QC",bb.counts);
            manifest.put("A_scale_median",aa.calibration()); manifest.put("B_scale_median",bb.calibration());
        }
        if(shared.isEmpty()) throw new IOException("No eligible common markers. Verify assembly, marker IDs and allele orientation");
        manifest.put("harmonization",Map.of("only_A",aOnly,"only_B",bOnly,"coordinate_mismatch",discordant,"allele_mismatch",alleles,"ambiguous",ambiguous,"B_swapped",flips,"shared",shared.size()));
        shared.sort(POSITION);
        double va=shared.stream().mapToDouble(r->r.sa*r.sa).average().orElseThrow();
        double vb=shared.stream().mapToDouble(r->r.sb*r.sb).average().orElseThrow();
        var model=CcGwasModel.fit(params,va,vb,warnings);
        try(var table=VariantScoreAnalysis.output(work,"weights.tsv","component","A1A0","B1B0")){
            for(var w:model.weights)table.printRecord(w.label(),w.a(),w.b());
        }
        try(var table=VariantScoreAnalysis.output(work,"model.tsv","component","value")){
            for(var e:model.components.entrySet())table.printRecord(e.getKey(),Double.isNaN(e.getValue())?"NA":e.getValue());
        }
        manifest.put("parameters",params);
        long candidates=0,tagged=0,significant=0;
        try(var table=VariantScoreAnalysis.output(work,"results.tsv","SNP","CHR","BP","EA","NEA","OLS_beta","OLS_se","OLS_pval","Exact_beta","Exact_se","Exact_pval","CCGWAS_signif",
                "Exact_ll_pval","Exact_lh_pval","Exact_hl_pval","Exact_hh_pval","potential_tagging_stresstest","A1A0_beta","A1A0_se","A1A0_pval","B1B0_beta","B1B0_se","B1B0_pval")){
            for(int i=0;i<shared.size();i++){
                Marker r=shared.get(i);
                var ols=r.score(model.weights.get(0),model.rho);
                var exact=r.score(model.weights.get(1),model.rho);
                if(!Double.isFinite(ols.z()) || !Double.isFinite(exact.z())) throw new IOException("Undefined contrast for "+r.id+"; check the genetic and error covariance parameters");
                boolean candidate=CcGwasModel.nominal(ols.p(),exact.p());
                boolean flag=candidate && tagged(shared,i,model.weights.get(1),model.rho);
                double[] cp=new double[4];boolean pass=candidate && !flag;
                for(int j=0;j<4;j++) {
                    cp[j]=r.score(model.weights.get(j+2),model.rho).p();
                    pass &= cp[j]<CcGwasModel.EXACT_CUTOFF;
                }
                if(candidate)candidates++; if(flag)tagged++; if(pass)significant++;
                table.printRecord(r.id,r.chr,r.bp,r.ea,r.nea,ols.beta(),ols.se(),ols.p(),exact.beta(),exact.se(),exact.p(),pass?1:0,
                        cp[0],cp[1],cp[2],cp[3],candidate?(flag?"1":"0"):"NA",r.za*r.sa,r.sa,r.pa,r.zb*r.sb,r.sb,r.pb);
            }
        }
        manifest.put("nominal_candidates",candidates); manifest.put("tagging_flags",tagged); manifest.put("significant",significant);
    }
    private static boolean ambiguous(String ea,String nea){
        return ea.equals("A") && nea.equals("T") || ea.equals("T") && nea.equals("A")
                || ea.equals("G") && nea.equals("C") || ea.equals("C") && nea.equals("G");
    }
    private static boolean better(Marker r,double value,Marker best,double current){
        return value>current || value==current && r.id.compareTo(best.id)<0;
    }
    static boolean tagged(List<Marker> sorted,int i,CcGwasModel.Weights exact,double rho) throws IOException {
        Marker lead=sorted.get(i),joint=lead,topA=lead,topB=lead;
        int left=i;
        while(left>0 && sorted.get(left-1).chr==lead.chr && (long)lead.bp-sorted.get(left-1).bp<1_000_000)left--;
        for(int j=left;j<sorted.size();j++){
            Marker r=sorted.get(j);
            if(r.chr!=lead.chr || (long)r.bp-lead.bp>=1_000_000)break;
            if(better(r,r.za*r.zb,joint,joint.za*joint.zb))joint=r;
            if(better(r,Math.abs(r.za),topA,Math.abs(topA.za)))topA=r;
            if(better(r,Math.abs(r.zb),topB,Math.abs(topB.zb)))topB=r;
        }
        double c=CcGwasModel.EXACT_CUTOFF;
        Marker strongest=Math.abs(topA.za)>=Math.abs(topB.zb)?topA:topB;
        if(Math.min(joint.na,joint.nb)<40000 && strongest.score(exact,rho).p()>c) return true;
        double lz=lead.score(exact,rho).z();
        double relativeSignal=Math.max(Math.abs(lz/topA.za),Math.abs(lz/topB.zb));
        if(relativeSignal<.5) return true;
        boolean jointNull=joint.score(exact,rho).p()>c && Math.abs(joint.za)-Math.abs(topA.za)>-1 && Math.abs(joint.zb)-Math.abs(topB.zb)>-1;
        double relativeDifference=Math.abs(lead.za/joint.za-lead.zb/joint.zb);
        if(jointNull && relativeDifference<1) return true;
        if(Double.isNaN(relativeSignal) || jointNull && Double.isNaN(relativeDifference))
            throw new IOException("Undefined differential-tagging ratio for "+lead.id+"; inspect monomorphic or zero-signal predictors in the neighborhood");
        return false;
    }
}
