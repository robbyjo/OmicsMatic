/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.apache.commons.math3.linear.*;
import org.apache.commons.math3.optim.MaxEval;
import org.apache.commons.math3.optim.nonlinear.scalar.GoalType;
import org.apache.commons.math3.optim.univariate.*;

/** Profiled Gaussian likelihood for a single grouping factor, including diagonal prior weights. */
final class Lme4Gaussian {
    private final Lme4Data data;
    private final int p, df;
    private final boolean reml;
    private final int[] group;
    private final double[] weight, yMean, centeredResponse;
    private final double[][] xMean, within;
    private final double[] rhs;
    private final double logWeight;

    private Lme4Gaussian(Lme4Data data, boolean reml) throws IOException {
        this.data=data;this.reml=reml;
        int n=data.y().length;
        p=data.x()[0].length;df=reml?n-p:n;
        var labels=new LinkedHashMap<String,Integer>();
        group=new int[n];
        for(int i=0;i<n;i++) group[i]=labels.computeIfAbsent(data.groups().get(i),k->labels.size());
        if(labels.size()>=n) throw new IOException("Gaussian random intercepts need repeated observations within at least one group");
        weight=new double[labels.size()];yMean=new double[weight.length];xMean=new double[weight.length][p];
        within=new double[p][p];rhs=new double[p];centeredResponse=new double[n];
        double sumLog=0;
        for(int i=0;i<n;i++){
            int g=group[i];double w=data.weight()[i];
            sumLog+=Math.log(w); weight[g]+=w;
            centeredResponse[i]=data.y()[i]-data.offset()[i];
            yMean[g]+=w*centeredResponse[i];
            for(int j=0;j<p;j++) xMean[g][j]+=w*data.x()[i][j];
        }
        logWeight=sumLog;
        for(int g=0;g<weight.length;g++){
            yMean[g]/=weight[g];for(int j=0;j<p;j++) xMean[g][j]/=weight[g];
        }
        for(int i=0;i<n;i++){
            int g=group[i];double w=data.weight()[i];centeredResponse[i]-=yMean[g];
            for(int j=0;j<p;j++){
                double weighted=w*(data.x()[i][j]-xMean[g][j]);
                rhs[j]+=weighted*centeredResponse[i];
                for(int k=0;k<=j;k++) within[j][k]+=weighted*(data.x()[i][k]-xMean[g][k]);
            }
        }
    }

    private record Profile(double objective, double logDet, double rss, double[] beta, RealMatrix inv) {}

    private Profile profile(double ratio){
        double[][] a=new double[p][];for(int j=0;j<p;j++) a[j]=within[j].clone();
        double[] b=rhs.clone();
        double logDet=-logWeight;
        for(int g=0;g<weight.length;g++){
            double denom=1+ratio*weight[g],w=weight[g]/denom;
            logDet+=Math.log1p(ratio*weight[g]);
            for(int j=0;j<p;j++){
                double wx=w*xMean[g][j];
                b[j]+=wx*yMean[g];
                for(int k=0;k<=j;k++) a[j][k]+=wx*xMean[g][k];
            }
        }
        for(int j=0;j<p;j++) for(int k=0;k<j;k++) a[k][j]=a[j][k];
        // Scale the information matrix before solving so predictor units do not determine rank.
        double[] scale=new double[p];
        for(int j=0;j<p;j++){
            scale[j]=Math.sqrt(a[j][j]);
            if(!(scale[j]>0)) throw new IllegalArgumentException("The fixed-effect design is rank deficient; inspect constant columns");
        }
        for(int j=0;j<p;j++){
            b[j]/=scale[j];
            for(int k=0;k<p;k++) a[j][k]/=scale[j]*scale[k];
        }
        var chol=new CholeskyDecomposition(new Array2DRowRealMatrix(a,false),1e-11,1e-13);
        var solver=chol.getSolver();
        double[] beta=solver.solve(new ArrayRealVector(b,false)).toArray();var inv=solver.getInverse();
        for(int j=0;j<p;j++){
            beta[j]/=scale[j];
            if(reml) logDet+=2*(Math.log(chol.getL().getEntry(j,j))+Math.log(scale[j]));
            for(int k=0;k<p;k++) inv.setEntry(j,k,inv.getEntry(j,k)/(scale[j]*scale[k]));
        }
        double rss=0;
        for(int i=0;i<group.length;i++){
            double r=centeredResponse[i];
            for(int j=0;j<p;j++) r-=(data.x()[i][j]-xMean[group[i]][j])*beta[j];
            rss+=data.weight()[i]*r*r;
        }
        for(int g=0;g<weight.length;g++){
            double r=yMean[g]-dot(xMean[g],beta);
            rss+=weight[g]/(1+ratio*weight[g])*r*r;
        }
        double objective=logDet+df*(1+Math.log(2*Math.PI)+Math.log(rss/df));
        if(!Double.isFinite(objective)) throw new IllegalArgumentException("No finite Gaussian likelihood. Inspect the response and model rank");
        return new Profile(objective,logDet,rss,beta,inv);
    }
    private static double dot(double[] x,double[] beta){
        double value=0;for(int j=0;j<x.length;j++)value+=x[j]*beta[j];return value;
    }
    static Lme4Native.Fit fit(Lme4Data data, boolean reml, boolean satterthwaite, List<String> warnings) throws IOException {
        return new Lme4Gaussian(data,reml).estimate(satterthwaite,warnings);
    }

    private Lme4Native.Fit estimate(boolean inference,List<String> warnings) throws IOException {
        Profile zero=profile(0);
        double upper=1, previous=zero.objective;
        while(true){
            double next=profile(Math.expm1(upper)).objective;
            if(next>=previous) break;
            if(upper>=32) throw new IOException("The Gaussian variance ratio has no finite interior upper bound");
            previous=next;upper*=2;
        }
        var search=new BrentOptimizer(1e-11,1e-13);
        double t=search.optimize(new MaxEval(200),new UnivariateObjectiveFunction(value->profile(Math.expm1(value)).objective),
                GoalType.MINIMIZE,new SearchInterval(0,upper)).getPoint();
        double ratio=Math.expm1(t);
        Profile best=profile(ratio);
        if(zero.objective<=best.objective+4*Math.ulp(best.objective)){ratio=0;best=zero;}
        double variance=best.rss/df;
        double[] se=new double[p];for(int j=0;j<p;j++) se[j]=Math.sqrt(best.inv.getEntry(j,j)*variance);
        double[] intercepts=new double[group.length],fitted=new double[group.length];
        for(int i=0;i<group.length;i++){
            int g=group[i];
            intercepts[i]=ratio*weight[g]/(1+ratio*weight[g])*(yMean[g]-dot(xMean[g],best.beta));
            fitted[i]=data.offset()[i]+dot(data.x()[i],best.beta)+intercepts[i];
        }
        double[] degrees=inference ? satterthwaite(best,variance,Math.sqrt(ratio),warnings) : null;
        return new Lme4Native.Fit(best.beta,se,intercepts,fitted,variance*ratio,variance,-0.5*best.objective,
                Math.sqrt(ratio)<1e-4,degrees,reml?"Gaussian REML":"Gaussian ML");
    }
    /** Delta method on theta = sigma_group/sigma and log(sigma), using observed likelihood curvature. */
    private double[] satterthwaite(Profile center,double variance,double theta,List<String> warnings){
        double h=Math.cbrt(Math.ulp(1.0))*(1+theta)*16;
        Profile plus=profile((theta+h)*(theta+h)),minus=profile((theta-h)*(theta-h));
        double h11=(plus.logDet-2*center.logDet+minus.logDet+(plus.rss-2*center.rss+minus.rss)/variance)/(h*h);
        double h12=-(plus.rss-minus.rss)/(h*variance), h22=4*center.rss/variance;
        var eigen=new EigenDecomposition(new Array2DRowRealMatrix(new double[][]{{h11,h12},{h12,h22}},false));
        double[] degrees=new double[p];
        if(eigen.getRealEigenvalue(1)<=1e-8)
            warnings.add("The variance-parameter Hessian has a nonpositive or near-zero eigenvalue. Satterthwaite inference uses the positive subspace.");
        for(int j=0;j<p;j++){
            double c=variance*center.inv.getEntry(j,j);
            double derivative=variance*(plus.inv.getEntry(j,j)-minus.inv.getEntry(j,j))/(2*h);
            double varC=0;
            for(int k=0;k<2;k++){
                double lambda=eigen.getRealEigenvalue(k);
                if(lambda<=1e-8) continue;
                var direction=eigen.getEigenvector(k);
                double projection=derivative*direction.getEntry(0)+2*c*direction.getEntry(1);
                varC+=2*projection*projection/lambda;
            }
            degrees[j]=varC>0 ? 2*c*c/varC : Double.NaN;
        }
        return degrees;
    }
}
