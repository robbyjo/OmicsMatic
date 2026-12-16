/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import org.apache.commons.math3.optim.MaxEval;
import org.apache.commons.math3.optim.nonlinear.scalar.GoalType;
import org.apache.commons.math3.optim.univariate.*;
import org.apache.commons.math3.util.CombinatoricsUtils;

/** Haploid X haplotype-copying likelihood on allele-oriented read counts. */
final class HapconModel {
    record Site(HaprohInference.Marker marker, double contaminantFrequency, double logChoose) {
        static Site of(HaprohInference.Marker marker, double frequency) {
            return new Site(marker, frequency, CombinatoricsUtils.binomialCoefficientLog(marker.depth(),marker.observed()));
        }
    }
    record Fit(double contamination, double lower95, double upper95, double logLikelihood,
               double curvature, String status, double[] x, double[] profile) {}

    final List<Site> sites;
    final int haplotypes;
    private final double error, copyError;
    private final double[] stay, jump, forward;

    HapconModel(List<Site> sites, int haplotypes, double error, double copyError, double jumpRate) {
        if (sites.size()<2 || haplotypes<2) throw new IllegalArgumentException("At least two covered sites and two phased haplotypes are required");
        if (!Double.isFinite(error) || error<0 || error>1 || !Double.isFinite(copyError) || copyError<0 || copyError>1 ||
                !Double.isFinite(jumpRate) || jumpRate<0) throw new IllegalArgumentException("Invalid error probability or jump rate");
        this.sites=List.copyOf(sites);
        this.haplotypes=haplotypes;
        this.error=error;
        this.copyError=copyError;
        forward=new double[haplotypes]; stay=new double[sites.size()]; jump=new double[sites.size()];
        var parameters=new HaprohInference.Parameters(0,0,jumpRate,error,copyError,0);
        for (int i=1; i<sites.size(); i++) {
            double gap=sites.get(i).marker.map()-sites.get(i-1).marker.map();
            var transition=HaprohInference.transition(parameters,gap,haplotypes);
            stay[i]=transition.sameExtra(); jump[i]=transition.otherCopy();
        }
    }

    private static double logMass(int alt, int ref, double p) {
        if (p<0 || p>1) return Double.NaN;
        return (alt==0 ? 0 : alt*Math.log(p))+(ref==0 ? 0 : ref*Math.log1p(-p));
    }
    private static double mix(double x, double y, double weightY) {
        if (weightY==0) return x;
        if (weightY==1) return y;
        double a=x+Math.log1p(-weightY), b=y+Math.log(weightY);
        double max=Math.max(a,b);
        return max==Double.NEGATIVE_INFINITY ? max : max+Math.log1p(Math.exp(Math.min(a,b)-max));
    }

    /** Release 0.70 starts the full-memory recursion at the uniform prior and skips the first emission. */
    double logLikelihood(double contamination) {
        Arrays.fill(forward,1.0/haplotypes);
        double value=0;
        for (int i=1; i<sites.size(); i++) {
            Site site=sites.get(i);
            var marker=site.marker;
            int alt=marker.observed(), ref=marker.depth()-alt;
            double fromContaminant=error+(1-2*error)*site.contaminantFrequency;
            double p0=error+contamination*(fromContaminant-error);
            double p1=1-error+contamination*(fromContaminant-(1-error));
            double log0=logMass(alt,ref,p0), log1=logMass(alt,ref,p1);
            double refLog=mix(log0,log1,copyError), altLog=mix(log1,log0,copyError);
            double shift=marker.altCount()==0 ? refLog : marker.altCount()==haplotypes ? altLog : Math.max(refLog,altLog);
            if (!Double.isFinite(shift)) return shift;
            double refEmission=marker.altCount()==haplotypes ? 0 : Math.exp(refLog-shift);
            double altEmission=marker.altCount()==0 ? 0 : Math.exp(altLog-shift);
            double sum=0;
            for (int j=0;j<haplotypes;j++) {
                double copied=forward[j]*stay[i]+jump[i];
                forward[j]=copied*(marker.allele(j) ? altEmission : refEmission);
                sum+=forward[j];
            }
            if (!(sum>0)) return Double.NEGATIVE_INFINITY;
            for (int j=0;j<haplotypes;j++) forward[j]/=sum;
            value+=site.logChoose+shift+Math.log(sum);
        }
        return value;
    }
    Fit fit(int intervals) {
        if (intervals<2) throw new IllegalArgumentException("--grid must have at least two intervals");
        double[] x=new double[Math.addExact(intervals,1)], ll=new double[x.length];
        int best=0;
        for (int i=0;i<x.length;i++) {
            x[i]=0.5*i/intervals; ll[i]=logLikelihood(x[i]);
            if (ll[i]>ll[best]) best=i;
        }
        double mle=x[best], maximum=ll[best], min=Arrays.stream(ll).min().orElseThrow();
        if (!Double.isFinite(maximum)) throw new IllegalArgumentException("No finite likelihood on the model range");
        if (maximum-min<=Math.max(1e-12,32*Math.ulp(maximum)))
            return new Fit(Double.NaN,Double.NaN,Double.NaN,maximum,Double.NaN,"uninformative",x,ll);
        // An interior maximum can lie between a boundary and its first grid neighbor.
        for (int i=0;i<x.length;i++) {
            if ((i>0 && ll[i]<ll[i-1]) || (i<intervals && ll[i]<ll[i+1])) continue;
            double left=x[Math.max(0,i-1)], right=x[Math.min(intervals,i+1)];
            var optimum=new BrentOptimizer(1e-10,1e-12).optimize(new MaxEval(180),
                    new UnivariateObjectiveFunction(this::logLikelihood),GoalType.MAXIMIZE,new SearchInterval(left,right));
            if (optimum.getValue()>maximum+4*Math.ulp(maximum)) {
                mle=optimum.getPoint(); maximum=optimum.getValue();
            }
        }
        double step=1e-4;
        double left=logLikelihood(mle-step),right=logLikelihood(mle+step);
        double curvature=((maximum-left)+(maximum-right))/(step*step);
        if (!Double.isFinite(curvature) && mle==0) {
            double second=logLikelihood(2*step),third=logLikelihood(3*step);
            curvature=(-2*maximum+5*right-4*second+third)/(step*step);
        }
        String status=mle==0?"lower-bound":mle==0.5?"upper-bound":"interior";
        double radius=Double.NaN;
        if (Double.isFinite(curvature) && curvature>0) {
            if (mle==0) {
                double slope=(maximum-logLikelihood(1e-6))/1e-6;
                if (slope>0) radius=3.84/(slope+Math.sqrt(slope*slope+3.84*curvature));
            } else radius=1.96/Math.sqrt(curvature);
        }
        return new Fit(mle,mle-radius,mle+radius,maximum,curvature,status,x,ll);
    }
}
