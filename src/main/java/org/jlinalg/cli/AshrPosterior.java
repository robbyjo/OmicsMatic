/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.*;
import java.nio.file.*;
import java.util.*;
import java.util.function.DoubleUnaryOperator;

/** Per-observation inference and stable rank-wise error rates in the ashr Gaussian model. */
final class AshrPosterior {
    static final String[] HEADER={"id","betahat","sebetahat","NegativeProb","PositiveProb","lfsr","svalue","lfdr","qvalue","PosteriorMean","PosteriorSD"};
    private record Summary(double negative,double positive,double zero,double lfsr,double mean,double sd) { }
    private AshrPosterior() { }

    static void write(Path dir,List<AshrModel.Effect> obs,AshrModel.Prior prior,Map<String,String> opts,
                      Map<String,Object> manifest,List<String> warnings) throws IOException {
        boolean responsibilities=FollowupSupport.bool(opts,"responsibilities",false);
        double level=opts.containsKey("ci-level")?FollowupSupport.number(opts,"ci-level",0.95):0;
        if (opts.containsKey("ci-level") && !(level>0 && level<1)) throw new IllegalArgumentException("--ci-level must be in (0,1)");
        double prune=FollowupSupport.number(opts,"pi-thresh",1e-10);
        if (!(prune>=0 && prune<1)) throw new IllegalArgumentException("--pi-thresh must be in [0,1)");
        double[] active=prior.weights().clone();
        double sum=0;
        for (int j=0;j<active.length;j++) { if (active[j]<=prune) active[j]=0; sum+=active[j]; }
        if (sum==0) throw new IllegalArgumentException("No posterior component remains above --pi-thresh");
        for (int j=0;j<active.length;j++) active[j]/=sum;
        var components=prior.components();
        double[] full=new double[active.length], posterior=new double[active.length];
        int excluded=0, absentCi=0, missingIndex=0;
        int missingCount=(int) obs.stream().filter(e -> Double.isNaN(e.beta()) || Double.isNaN(e.se())).count();
        boolean nonfiniteWeight=false, nonunitWeight=false;
        double loglik=0, nullLoglik=0;
        var stats=new Summary[obs.size()];
        double[] lfsr=new double[obs.size()], lfdr=new double[obs.size()];
        try (var resp=responsibilities?Files.newBufferedWriter(dir.resolve("responsibilities.tsv")):null;
             var ci=level>0?Files.newBufferedWriter(dir.resolve("credible-intervals.tsv")):null) {
            if (resp!=null) {
                String[] h=new String[full.length+1]; h[0]="id";
                for (int j=0;j<components.length;j++) h[j+1]="component"+components[j].name();
                FollowupSupport.row(resp,h);
            }
            if (ci!=null) FollowupSupport.row(ci,new String[]{"id","lower","upper"});
            for (int i=0;i<obs.size();i++) {
                var e=obs.get(i);
                if (e.included()) {
                    double[] ll=new double[active.length];
                    for (int j=0;j<ll.length;j++) ll[j]=components[j].logLikelihood(e.beta(),e.se());
                    loglik+=normalize(prior.weights(),ll,full,e.id());
                    normalize(active,ll,posterior,e.id());
                    double z=e.beta()/e.se(); nullLoglik+=-0.5*z*z-Math.log(e.se())-0.5*Math.log(2*Math.PI);
                } else {
                    excluded++;
                    if (Double.isNaN(e.beta()) || Double.isNaN(e.se())) {
                        // comp_postprob.default assigns pi to an R matrix slice in column-major order.
                        // With several missing rows this can give nonunit component-weight sums.
                        for (int j=0;j<full.length;j++)
                            full[j]=prior.weights()[(int)(((long)j*missingCount+missingIndex)%full.length)];
                        missingIndex++;
                    } else {
                        double max=Double.NEGATIVE_INFINITY,total=0;
                        for (int j=0;j<full.length;j++) {
                            full[j]=Math.log(prior.weights()[j])+components[j].logLikelihood(e.beta(),e.se());
                            max=Math.max(max,full[j]);
                        }
                        for (int j=0;j<full.length;j++) { full[j]=Math.exp(full[j]-max);total+=full[j]; }
                        for (int j=0;j<full.length;j++) full[j]/=total;
                    }
                    double total=Arrays.stream(full).sum();
                    nonfiniteWeight |= !Double.isFinite(total);
                    nonunitWeight |= Double.isFinite(total) && Math.abs(total-1)>1e-8;
                    System.arraycopy(active,0,posterior,0,active.length);
                }
                Summary stat=summarize(e,components,posterior); stats[i]=stat;
                lfsr[i]=stat.lfsr; lfdr[i]=stat.zero;
                if (resp!=null) {
                    String[] r=new String[full.length+1]; r[0]=e.id();
                    for (int j=0;j<full.length;j++) r[j+1]=Double.isNaN(full[j])?"NaN":AshrModel.str(full[j]);
                    FollowupSupport.row(resp,r);
                }
                if (ci!=null) {
                    double lo=Double.NaN, hi=Double.NaN;
                    if (stat.sd==0) lo=hi=stat.mean;
                    else if (e.included()) {
                        double tail=(1-level)/2;
                        lo=(stat.negative<tail && stat.negative+stat.zero>tail) ? 0
                                : quantile(e,components,full,tail,stat.mean-2*stat.sd,stat.mean);
                        hi=(stat.positive<tail && stat.positive+stat.zero>tail) ? 0
                                : quantile(e,components,full,1-tail,stat.mean,stat.mean+2*stat.sd);
                    } else absentCi++;
                    FollowupSupport.row(ci,new String[]{e.id(),significant(lo),significant(hi)});
                }
            }
        }
        double[] svalue=cumulativeMeans(lfsr), qvalue=cumulativeMeans(lfdr);
        try (var out=Files.newBufferedWriter(dir.resolve("results.tsv"))) {
            FollowupSupport.row(out,HEADER);
            for (int i=0;i<obs.size();i++) {
                var e=obs.get(i); var z=stats[i];
                double[] data={e.beta(),e.se(),z.negative,z.positive,z.lfsr,svalue[i],z.zero,qvalue[i],z.mean,z.sd};
                String[] row=new String[HEADER.length];row[0]=e.id();
                for (int j=0;j<data.length;j++) row[j+1]=AshrModel.str(data[j]);
                FollowupSupport.row(out,row);
            }
        }
        if (excluded>0) warnings.add(excluded+" rows had a missing effect or a missing, zero, or infinite standard error. ashr assigns prior summaries to these rows, using its inclusive prior CDF at zero for NegativeProb. Their sign probabilities and error rates do not measure evidence from those rows.");
        if (responsibilities && (nonunitWeight || nonfiniteWeight))
            warnings.add("The original comp_postprob calculation yields nonunit or undefined component weights for excluded observations. Those entries are retained for source comparison. Use the exclusion counts and results.tsv before interpreting any weights.");
        if (absentCi>0) warnings.add("Credible intervals are undefined for "+absentCi+" excluded rows with positive prior SD; inspect their effects and standard errors.");
        manifest.put("rows",obs.size());manifest.put("excluded_rows",excluded);manifest.put("components",active.length);
        String unavailable=missingCount>0?"NA":"NaN";
        String logValue=excluded>0?unavailable:AshrModel.str(loglik);
        String lrValue=excluded>0?unavailable:AshrModel.str(loglik-nullLoglik);
        manifest.put("pi_thresh",prune); manifest.put("log_likelihood",logValue); manifest.put("log_likelihood_ratio",lrValue);
        try (var f=Files.newBufferedWriter(dir.resolve("likelihood.tsv"))) {
            FollowupSupport.row(f,new String[]{"loglik","logLR"});
            FollowupSupport.row(f,new String[]{logValue,lrValue});
        }
    }

    private static double normalize(double[] pi,double[] ll,double[] out,String id) {
        double max=Double.NEGATIVE_INFINITY,sum=0;
        for (int j=0;j<ll.length;j++) {
            out[j]=pi[j]==0 ? Double.NEGATIVE_INFINITY : Math.log(pi[j])+ll[j]; max=Math.max(max,out[j]);
        }
        if (!Double.isFinite(max)) throw new IllegalArgumentException("No finite mixture likelihood for "+id);
        for (int j=0;j<ll.length;j++) { out[j]=Math.exp(out[j]-max); sum+=out[j]; }
        for (int j=0;j<ll.length;j++) out[j]/=sum;
        return max+Math.log(sum);
    }

    private static Summary summarize(AshrModel.Effect e,AshrComponent[] c,double[] weights) {
        double mean=0, second=0, cdf=0, zero=0;
        for (int j=0;j<c.length;j++) {
            double w=weights[j];if (w==0) continue;
            if (c[j].zero()) zero+=w;
            if (e.included()) {
                var m=c[j].moments(e.beta(),e.se());mean+=w*m.mean();second+=w*m.secondMoment();
                cdf+=w*c[j].posteriorCdf(e.beta(),e.se(),0);
            } else {
                double m=c[j].priorMean(),s=c[j].priorSd(); mean+=w*m;second+=w*(s*s+m*m);
                cdf+=w*c[j].priorCdf(0);
            }
        }
        double negative=Math.max(0,e.included()?cdf-zero:cdf);
        double positive=Math.max(0,1-negative-zero);
        double lfsr=Math.max(0,negative>0.5*(1-zero)?1-negative:negative+zero);
        double sd=Math.sqrt(Math.max(0,Math.max(0,second)-mean*mean));
        if (!Double.isFinite(mean+sd+cdf)) throw new IllegalArgumentException("Nonfinite posterior for "+e.id());
        return new Summary(negative,positive,zero,lfsr,mean,sd);
    }

    private static double[] cumulativeMeans(double[] x) {
        Integer[] order=new Integer[x.length]; for (int i=0;i<order.length;i++) order[i]=i;
        Arrays.sort(order,Comparator.comparingDouble(i -> x[i]));
        double total=0;double[] y=new double[x.length];
        for (int j=0;j<order.length;j++) { total+=x[order[j]];y[order[j]]=total/(j+1); }
        return y;
    }

    private static String significant(double x) {
        if (!Double.isFinite(x)) return AshrModel.str(x);
        return Double.toString(BigDecimal.valueOf(x).round(new MathContext(4,RoundingMode.HALF_EVEN)).doubleValue());
    }

    private static double quantile(AshrModel.Effect e,AshrComponent[] c,double[] w,double p,double low,double high) {
        DoubleUnaryOperator f=z -> {
            double prob=0;
            for (int j=0;j<c.length;j++) if (w[j]>0) prob+=w[j]*c[j].posteriorCdf(e.beta(),e.se(),z);
            return prob-p;
        };
        // stats::uniroot(extendInt="upX"): expand the end(s) on the wrong side of the crossing.
        double leftStep=.01*Math.max(1e-4,Math.abs(low)),rightStep=.01*Math.max(1e-4,Math.abs(high));
        double fl=f.applyAsDouble(low),fh=f.applyAsDouble(high);
        for (int i=0;i<1000 && (fl>0 || fh<0);i++) {
            if (fl>0) { low-=leftStep;leftStep*=2;fl=f.applyAsDouble(low); }
            if (fh<0) { high+=rightStep;rightStep*=2;fh=f.applyAsDouble(high); }
        }
        if (!(fl<=0 && fh>=0)) throw new IllegalArgumentException("Credible interval cannot be bracketed for "+e.id());
        return root(f,low,high,fl,fh);
    }

    /** Brent's bracketed solver with the upstream absolute tolerance of 0.001. */
    private static double root(DoubleUnaryOperator f,double a,double b,double fa,double fb) {
        if (fa==0) return a;
        if (fb==0) return b;
        double c=a,fc=fa;
        for (int n=0;n<1000;n++) {
            double previous=b-a;
            if (Math.abs(fc)<Math.abs(fb)) { a=b;b=c;c=a;fa=fb;fb=fc;fc=fa; }
            double tol=2*Math.ulp(1.0)*Math.abs(b)+0.0005;
            double step=(c-b)/2;
            if (fb==0 || Math.abs(step)<=tol) return b;
            if (Math.abs(previous)>=tol && Math.abs(fa)>Math.abs(fb)) {
                double p,q,s=fb/fa;
                if (a==c) { p=(c-b)*s; q=1-s; }
                else {
                    double r=fa/fc,t=fb/fc;
                    p=s*((c-b)*r*(r-t)-(b-a)*(t-1));q=(r-1)*(t-1)*(s-1);
                }
                if (p>0) q=-q; else p=-p;
                if (p<.75*(c-b)*q-Math.abs(tol*q)/2 && p<Math.abs(previous*q/2)) step=p/q;
            }
            if (Math.abs(step)<tol) step=step>0?tol:-tol;
            a=b;fa=fb;b+=step;fb=f.applyAsDouble(b);
            if ((fb>0 && fc>0)||(fb<0 && fc<0)) { c=a;fc=fa; }
        }
        throw new IllegalArgumentException("Credible interval root did not converge");
    }
}
