/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import jdistlib.Beta;
import jdistlib.NegBinomial;
import org.jlinalg.mrpresso.MrPressoRandom;

/** Tag-wise discrimination on observed sample-tag counts. */
final class Demultiplex2Model {
    private Demultiplex2Model() {}
    record Options(double cosine,double cutoff,int iterations,double tolerance,int minClass,int maxClass,
                   double loQuantile,double hiQuantile,int seed) {}
    record Estimate(Demultiplex2Glm.Fit background,Demultiplex2Glm.Fit positive,double prior,int iterations,
                    double logLikelihood,String status,int sampledFits,double[] probability,double[] residual) {}
    static double quantile(int[] ordered,double q) {
        double index=(ordered.length-1)*q;
        int a=(int)index;
        return ordered[a]+(index-a)*(ordered[Math.min(a+1,ordered.length-1)]-ordered[a]);
    }

    static Estimate estimate(int[] tag,int[] total,double[] logTotal,double[] norm,double lower,double upper,
                             Options options,MrPressoRandom rng) {
        int n=total.length;
        double[] post=new double[n],residual=new double[n];
        Arrays.fill(residual,Double.NaN);
        for (int i=0;i<n;i++) post[i]=tag[i]/norm[i]>options.cosine?1:0;
        double prev=0,q=0,prior=0;
        int sampled=0,iter=0;
        boolean limit=false,converged=false;
        Demultiplex2Glm.Fit bg=null,pos=null;
        try {
            for (iter=1;iter<=options.iterations;iter++) {
                int[] bgRows=new int[n],fgRows=new int[n];
                int allPositive=0,nb=0,nf=0;
                double sum=0;
                for (int i=0;i<n;i++) {
                    boolean isFg=post[i]>0.5;
                    if (isFg) allPositive++;
                    sum+=post[i];
                    if (total[i]>=lower && total[i]<=upper) {
                        if (isFg) fgRows[nf++]=i;
                        else bgRows[nb++]=i;
                    }
                }
                if (Math.min(allPositive,n-allPositive)<options.minClass) {
                    throw new IllegalArgumentException("insufficient positive or negative cells before fitting ("+allPositive+"/"+(n-allPositive)+")");
                }
                prior=sum/n;
                if (nb>options.maxClass) sampled++;
                if (nf>options.maxClass) sampled++;
                // Both classes are sampled before either regression is attempted.
                int[] negative=select(bgRows,nb,options.maxClass,rng),positive=select(fgRows,nf,options.maxClass,rng);
                bg=regression(negative,tag,total,logTotal,false);
                pos=regression(positive,tag,total,logTotal,true);
                limit|=bg.iterationLimit() || pos.iterationLimit();
                q=0;
                for (int i=0;i<n;i++) {
                    double m0=bg.mean(logTotal[i]),m1=pos.mean(logTotal[i]);
                    double l0=tag[i]<m0?1:NegBinomial.density_mu(tag[i],bg.theta(),m0,false);
                    int other=total[i]-tag[i];
                    double l1=NegBinomial.density_mu(other<m1?Math.ceil(m1):other,pos.theta(),m1,false);
                    double weighted1=prior*l1;
                    double evidence=(1-prior)*l0+weighted1;
                    if (!(evidence>0 && Double.isFinite(evidence))) {
                        throw new IllegalArgumentException("both weighted tag likelihoods underflowed or became nonfinite");
                    }
                    post[i]=weighted1/evidence;
                    q+=Math.log(evidence);
                }
                if (Math.abs(q-prev)<options.tolerance) {converged=true;break;}
                prev=q;
            }
        } catch (IllegalArgumentException failure) {
            Arrays.fill(post,0);
            return new Estimate(null,null,Double.NaN,iter,Double.NaN,"failed: "+failure.getMessage(),sampled,post,residual);
        }
        for (int i=0;i<n;i++) {
            double mean=bg.mean(logTotal[i]);
            residual[i]=(tag[i]-mean)/Math.sqrt(mean*(1+mean/bg.theta()));
        }
        // Original computes randomized quantile residuals for each class even with plotting off.
        // Consume only non-degenerate uniforms so the next genuinely sampled model uses the same stream.
        if (n>options.maxClass) {
            advanceResidualStream(tag,total,logTotal,bg,false,rng);
            advanceResidualStream(tag,total,logTotal,pos,true,rng);
        }
        String status=converged?"converged":"maximum EM iterations";
        if (limit) status+="; negative-binomial iteration limit";
        return new Estimate(bg,pos,prior,Math.min(iter,options.iterations),q,status,sampled,post,residual);
    }

    private static int[] select(int[] candidates,int length,int max,MrPressoRandom rng) {
        if (length<=max) return Arrays.copyOf(candidates,length);
        if (length>10_000_000 && max<=length/2) throw new IllegalArgumentException("R hash sampling above ten million class cells requires the original provider");
        int[] result=new int[max];
        for (int i=0;i<max;i++) {
            int picked=rng.sampleIndex(length-i);
            result[i]=candidates[picked];candidates[picked]=candidates[length-i-1];
        }
        return result;
    }

    private static Demultiplex2Glm.Fit regression(int[] rows,int[] tag,int[] total,double[] logTotal,boolean complement) {
        int[] y=new int[rows.length];
        double[] x=new double[rows.length];
        for (int i=0;i<rows.length;i++) {
            int j=rows[i];
            y[i]=complement?total[j]-tag[j]:tag[j];
            x[i]=logTotal[j];
        }
        return Demultiplex2Glm.fit(x,y);
    }

    private static void advanceResidualStream(int[] tag,int[] total,double[] x,Demultiplex2Glm.Fit fit,
                                              boolean complement,MrPressoRandom rng) {
        for (int i=0;i<tag.length;i++) {
            int y=complement?total[i]-tag[i]:tag[i];
            double size=fit.theta(), p=size/(size+fit.mean(x[i]));
            double lo=y==0?0:Beta.cumulative(p,size,y,true,false);
            double hi=Beta.cumulative(p,size,y+1.0,true,false);
            if (Double.isFinite(lo) && Double.isFinite(hi) && hi>lo) rng.uniform();
        }
    }
}
