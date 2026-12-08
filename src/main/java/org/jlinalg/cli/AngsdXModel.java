/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.Callable;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.Executors;
import org.apache.commons.math3.special.Gamma;

/** The two site- and read-weighted estimators printed by ANGSD misc/contamination. */
final class AngsdXModel {
    record Estimate(int method, String likelihood, double moments, double momentsSe, double ml, double mlSe) {}
    record Result(List<Estimate> estimates, double flankRate, double snpRate, int mlReplicates) {}
    private record Observation(int depth,int errors,double frequency,int flankDepth,int flankErrors,double logChoose) {}
    private final Observation[] sites;
    private long flankErrors,flankDepth,snpErrors,snpDepth;
    private double sumFrequencies,sumMismatchFractions;

    private AngsdXModel(List<AngsdXInput.Site> input,boolean sampled) {
        sites=new Observation[input.size()];
        for (int i=0;i<sites.length;i++) {
            var site=input.get(i);
            int d=sampled ? 1 : site.depth(), e=sampled ? site.sampledError() : site.errors();
            int fd=sampled ? 8 : site.flankDepth(), fe=sampled ? site.sampledFlankErrors() : site.flankErrors();
            double coefficient=e==0 || e==d ? 0 : Gamma.logGamma(d+1.0)-Gamma.logGamma(e+1.0)-Gamma.logGamma(d-e+1.0);
            sites[i]=new Observation(d,e,site.nonMajorFrequency(),fd,fe,coefficient);
            flankErrors+=fe;flankDepth+=fd;snpErrors+=e;snpDepth+=d;
            sumFrequencies+=site.nonMajorFrequency();
            sumMismatchFractions+=e/(double)d;
        }
    }

    static Result fit(List<AngsdXInput.Site> sites,int maxJack,int threads,boolean skipFirstMl)
            throws InterruptedException,ExecutionException {
        int jack=maxJack<0 ? sites.size() : Math.min(maxJack,sites.size());
        List<Estimate> rows=new ArrayList<>();
        if (sites.isEmpty()) {
            for (int method=1;method<=2;method++) for (String model:List.of("old_llh","new_llh"))
                rows.add(new Estimate(method,model,Double.NaN,Double.NaN,Double.NaN,Double.NaN));
            return new Result(rows,Double.NaN,Double.NaN,0);
        }
        var reads=new AngsdXModel(sites,false);
        double eps=reads.errorRate(-1);
        for (int method=1;method<=2;method++) {
            var model=method==1 ? reads : new AngsdXModel(sites,true);
            for (boolean revised:new boolean[]{false,true}) {
                boolean skip=method==1 && skipFirstMl;
                double ml=skip ? -1 : model.ml(revised,-1);
                double se=skip || jack==0 ? -1 : sd(model.jackMl(revised,jack,threads));
                double[] moments=new double[sites.size()];
                for (int i=0;i<moments.length;i++) {
                    // Historical jackMom uses the other model's denominator, divides by the original N,
                    // and recomputes the flank error for each leave-one-site-out sample.
                    moments[i]=model.moments(!revised,i,model.errorRate(i));
                }
                rows.add(new Estimate(method,revised ? "new_llh" : "old_llh",
                        model.moments(revised,-1,eps),sd(moments),ml,se));
            }
        }
        return new Result(rows,eps,reads.snpErrors/(double)reads.snpDepth,jack);
    }

    private double errorRate(int omit) {
        if (omit<0) return flankErrors/(double)flankDepth;
        return (flankErrors-sites[omit].flankErrors)/(double)(flankDepth-sites[omit].flankDepth);
    }

    private double moments(boolean revised,int omit,double eps) {
        double top=sumMismatchFractions,bot=sumFrequencies;
        if (omit>=0) {top-=sites[omit].errors/(double)sites[omit].depth;bot-=sites[omit].frequency;}
        return (top/sites.length-eps)/(revised ? (bot/sites.length)*(1-4.0*eps/3) : bot/sites.length-eps);
    }

    private double ml(boolean revised,int omit) {
        if (sites.length==0 || (omit>=0 && sites.length==1)) return Double.NaN;
        double eps=errorRate(omit);
        return AngsdXBrent.minimum(x->{
            double logLikelihood=0;
            for (int i=0;i<sites.length;i++) if (i!=omit) {
                var s=sites[i];
                double p=revised ? x*s.frequency*(1-4*eps/3)+eps : (1-x)*eps+x*s.frequency;
                logLikelihood+=s.logChoose+s.errors*Math.log(p)+(s.depth-s.errors)*Math.log(1-p);
            }
            return -logLikelihood;
        },omit<0 ? 0.5-1e-6 : 0.5,omit<0 ? 0.0001 : 1e-6);
    }

    private double[] jackMl(boolean revised,int count,int workers) throws InterruptedException,ExecutionException {
        double[] values=new double[count];
        int n=Math.min(count,workers);
        var pool=Executors.newFixedThreadPool(n);
        try {
            var jobs=new ArrayList<Callable<Void>>(n);
            for (int j=0;j<n;j++) {
                int from=(int)((long)count*j/n),to=(int)((long)count*(j+1)/n);
                jobs.add(()->{for (int i=from;i<to;i++) values[i]=ml(revised,i);return null;});
            }
            for (var future:pool.invokeAll(jobs)) future.get();
        } finally {pool.shutdownNow();}
        return values;
    }

    private static double sd(double[] values) {
        if (values.length==0) return Double.NaN;
        double mean=0;
        for (double x:values) mean+=x;
        mean/=values.length;
        double squared=0;
        for (double x:values) squared+=(x-mean)*(x-mean);
        return Math.sqrt((values.length-1.0)/values.length*squared);
    }
}
