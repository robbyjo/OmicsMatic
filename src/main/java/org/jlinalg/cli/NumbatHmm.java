/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import jdistlib.math.MathFunctions;

final class NumbatHmm {
    private static final String[] STATES={"neu","theta_1_up","theta_1_down","theta_2_up","theta_2_down"};
    private record Group(String chrom,String segment) {}
    private record Site(long pos,String id,String gt,double k,double n,double phase,double theta) {}
    private static double emission(Site s,double theta,double gamma) {
        if (Double.isNaN(s.k) || Double.isNaN(s.n)) return 0;
        double a=(0.5+theta)*gamma,b=(0.5-theta)*gamma;
        return MathFunctions.lchoose(s.n,s.k)+MathFunctions.lbeta(s.k+a,s.n-s.k+b)-MathFunctions.lbeta(a,b);
    }
    private static double transition(int from,int to,double phase,double change) {
        if (from==0) return to==0?1-change:change/4;
        if (to==0) return change/2;
        if (from==to) return (1-change)*(1-phase);
        if ((from-1)/2==(to-1)/2) return (1-change)*phase;
        return change/4;
    }
    private static int[] decode(List<Site> sites,double theta,double gamma,double change) {
        double[] levels={0,theta,-theta,0.4,-0.4},previous=new double[5],current=new double[5];
        byte[][] parent=new byte[sites.size()][5];
        for (int i=0;i<sites.size();i++) {
            Site site=sites.get(i);
            for (int state=0;state<5;state++) {
                double best=-Math.log(5);
                if (i>0) {
                    best=Double.NEGATIVE_INFINITY;
                    for (int prev=0;prev<5;prev++) {
                        double score=previous[prev]+Math.log(transition(prev,state,site.phase,change));
                        if (score>best) {best=score;parent[i][state]=(byte)prev;}
                    }
                }
                current[state]=best+emission(site,levels[state],gamma);
            }
            double[] swap=current;current=previous;previous=swap;
        }
        int[] states=new int[sites.size()];
        int last=states.length-1;
        states[last]=NumbatPosterior.max(previous,5);
        for (int i=last;i>0;i--) states[i-1]=parent[i][states[i]];
        return states;
    }
    private static void phase(Group group,List<Site> sites,double gamma,
                              VariantScoreAnalysis.TableWriter out,VariantScoreAnalysis.TableWriter summary) throws IOException {
        int n=sites.size();
        double[][] alpha=new double[n][2],e=new double[n][2];
        double ll=0,neutral=0;
        for (int i=0;i<n;i++) {
            Site site=sites.get(i);
            double stay=Math.log1p(-site.phase),flip=Math.log(site.phase);
            for (int s=0;s<2;s++) {
                e[i][s]=emission(site,s==0?site.theta:-site.theta,gamma);
                double pred=i==0?-Math.log(2):NumbatTable.logAdd(alpha[i-1][s]+stay,alpha[i-1][1-s]+flip);
                alpha[i][s]=pred+e[i][s];
            }
            double scale=NumbatTable.logAdd(alpha[i][0],alpha[i][1]);
            alpha[i][0]-=scale;alpha[i][1]-=scale;ll+=scale;
            neutral+=Double.isNaN(site.k)||Double.isNaN(site.n)?Double.NaN:emission(site,0,gamma);
        }
        double[] up=new double[n],beta={0,0};
        for (int i=n-1;i>=0;i--) {
            double a=alpha[i][0]+beta[0],b=alpha[i][1]+beta[1];
            up[i]=Math.exp(a-NumbatTable.logAdd(a,b));
            if (i>0) {
                double stay=Math.log1p(-sites.get(i).phase),flip=Math.log(sites.get(i).phase);
                a=beta[0]+e[i][0]; b=beta[1]+e[i][1];
                beta[0]=NumbatTable.logAdd(a+stay,b+flip); beta[1]=NumbatTable.logAdd(a+flip,b+stay);
                double scale=NumbatTable.logAdd(beta[0],beta[1]);beta[0]-=scale;beta[1]-=scale;
            }
        }
        for (int i=0;i<n;i++) {
            Site site=sites.get(i);String label="NA";
            if (n>1 && (site.gt.equals("1|0")||site.gt.equals("0|1")))
                label=((up[i]>=0.5)==site.gt.equals("1|0"))?"major":"minor";
            out.printRecord(group.chrom,group.segment,site.pos,site.id,n==1?"NA":up[i],label);
        }
        summary.printRecord(group.chrom,group.segment,n,ll,neutral,n==1?0:ll-neutral);
    }
    static void run(String op,Map<String,String> opt,Path work,Map<String,Object> manifest,List<String> warnings) throws IOException {
        boolean segment=op.equals("allele-segment");
        double theta=NumbatTable.numeric(opt.getOrDefault("theta",segment?"0.08":"0.2"),"theta",false);
        double gamma=NumbatTable.numeric(opt.getOrDefault("gamma","20"),"gamma",false);
        double change=NumbatTable.numeric(opt.getOrDefault("change","1e-5"),"change",false);
        if (theta<0 || theta>=0.5 || gamma<=0 || change<0 || change>1) throw new IOException("Require theta in [0,0.5), gamma positive and change in [0,1]");
        var groups=new LinkedHashMap<Group,List<Site>>();
        long observations=0,missing=0;
        try (var table=new NumbatTable(ExpansionHunterCli.input(opt,"input",manifest),"CHROM","POS","pAD","DP","p_s")) {
            boolean hasRowTheta=!segment && table.has("theta");
            for (CSVRecord row; (row=table.next())!=null;) {
                double k=NumbatTable.missing(row.get("pAD"))?Double.NaN:NumbatTable.count(row,"pAD");
                double n=NumbatTable.missing(row.get("DP"))?Double.NaN:NumbatTable.count(row,"DP");
                if (Double.isNaN(k)||Double.isNaN(n)) missing++;
                double p=NumbatTable.numeric(row.get("p_s"),"p_s",false);
                double deviation=hasRowTheta?NumbatTable.numeric(row.get("theta"),"theta",false):theta;
                if (k>n || p<0 || p>1 || deviation<0 || deviation>=0.5) throw new IOException("Invalid count or HMM parameter at row "+row.getRecordNumber());
                var g=new Group(row.get("CHROM"),table.has("seg")?row.get("seg"):".");
                var values=groups.computeIfAbsent(g,key->new ArrayList<>());
                long pos=NumbatTable.count(row,"POS");
                if (!values.isEmpty() && pos<values.get(values.size()-1).pos) throw new IOException("Sort each chromosome and segment by position before inference");
                values.add(new Site(pos,table.has("snp_id")?row.get("snp_id"):".",table.has("GT")?row.get("GT"):".",k,n,p,deviation));
                observations++;
            }
        }
        if (segment) {
            try (var out=VariantScoreAnalysis.output(work,"states.tsv","CHROM","seg","POS","snp_id","state");
                 var runs=VariantScoreAnalysis.output(work,"segments.tsv","CHROM","seg","start_pos","end_pos","sites","state")) {
                for (var entry:groups.entrySet()) {
                    Group g=entry.getKey();List<Site> sites=entry.getValue();
                    int[] state=decode(sites,theta,gamma,change);
                    int start=0;
                    for (int i=0;i<state.length;i++) {
                        Site site=sites.get(i);
                        out.printRecord(g.chrom,g.segment,site.pos,site.id,STATES[state[i]]);
                        if (i+1==state.length || state[i]!=state[i+1]) {
                            runs.printRecord(g.chrom,g.segment,sites.get(start).pos,site.pos,i-start+1,STATES[state[i]]);
                            start=i+1;
                        }
                    }
                }
            }
        } else {
            try (var out=VariantScoreAnalysis.output(work,"sites.tsv","CHROM","seg","POS","snp_id","p_up","haplo_post");
                 var sum=VariantScoreAnalysis.output(work,"likelihoods.tsv","CHROM","seg","sites","log_likelihood","neutral_log_likelihood","LLR")) {
                for (var entry:groups.entrySet()) phase(entry.getKey(),entry.getValue(),gamma,out,sum);
            }
        }
        manifest.put("sites",observations);manifest.put("groups",groups.size());manifest.put("missing_emissions",missing);
        manifest.put("gamma",gamma);manifest.put("theta",theta);if (segment) manifest.put("change",change);
        if (missing>0) warnings.add(missing+" sites have missing counts. The HMM gives them neutral emission weight. Affected two-state null likelihoods are undefined.");
        if (observations==0) warnings.add("No sites were supplied for HMM inference.");
    }
}
