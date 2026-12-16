/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import jdistlib.NegBinomial;
import org.apache.commons.math3.special.Gamma;

/** Two-parameter log-mean GLM with an estimated negative-binomial size. */
final class Demultiplex2Glm {
    private Demultiplex2Glm() {}
    record Fit(double intercept, double slope, double theta, boolean iterationLimit) {
        double mean(double logTotal) { return Math.exp(intercept+slope*logTotal); }
    }
    private record Regression(double intercept, double slope, double[] mean, boolean limit) {}
    private record Size(double value, boolean limit) {}
    private static final int LIMIT=25;
    private static final double EPS=1e-8;

    static Fit fit(double[] x, int[] y) {
        if (x.length<2) throw new IllegalArgumentException("fewer than two cells after count-window selection");
        double[] mu=new double[x.length];
        for (int i=0;i<y.length;i++) mu[i]=y[i]+0.1;
        Regression beta=regress(x,y,mu,Double.POSITIVE_INFINITY);
        Size size=dispersion(y,beta.mean);
        double ll=logLikelihood(y,beta.mean,size.value);
        double dfScale=Math.sqrt(2*Math.max(1,y.length-2));
        double change=Double.POSITIVE_INFINITY;
        int iteration=0;
        boolean limited=beta.limit || size.limit;
        while (iteration<LIMIT && change>EPS) {
            double[] previous=beta.mean;
            beta=regress(x,y,previous,size.value);
            Size next=dispersion(y,previous);
            double nextLl=logLikelihood(y,beta.mean,next.value);
            change=Math.abs(nextLl-ll)/dfScale+Math.abs(next.value-size.value);
            size=next;ll=nextLl;
            limited|=beta.limit || size.limit;
            iteration++;
        }
        return new Fit(beta.intercept,beta.slope,size.value,limited || change>EPS);
    }

    private static Regression regress(double[] x,int[] y,double[] initial,double theta) {
        double[] mu=initial.clone(),weight=new double[x.length],z=new double[x.length];
        double old=deviance(y,mu,theta),a=0,b=0;
        for (int iter=0;iter<LIMIT;iter++) {
            double sw=0,wx=0,wz=0;
            for (int i=0;i<x.length;i++) {
                weight[i]=mu[i]/(1+mu[i]/theta);
                z[i]=Math.log(mu[i])+(y[i]-mu[i])/mu[i];
                sw+=weight[i];wx+=weight[i]*x[i];wz+=weight[i]*z[i];
            }
            double xm=wx/sw,zm=wz/sw,xx=0,xz=0;
            for (int i=0;i<x.length;i++) {
                double v=x[i]-xm;
                xx+=weight[i]*v*v;xz+=weight[i]*v*(z[i]-zm);
            }
            // R drops the aliased slope in an intercept-only fit. Refuse an extrapolated slope.
            if (!(xx>1e-24*sw)) throw new IllegalArgumentException("constant total count in fitted class");
            b=xz/xx;a=zm-b*xm;
            for (int i=0;i<x.length;i++) {
                mu[i]=Math.exp(a+b*x[i]);
                if (!(mu[i]>0 && Double.isFinite(mu[i]))) throw new IllegalArgumentException("nonfinite fitted mean");
            }
            double dev=deviance(y,mu,theta);
            if (Math.abs(dev-old)<EPS*(0.1+Math.abs(dev))) return new Regression(a,b,mu,false);
            old=dev;
        }
        return new Regression(a,b,mu,true);
    }

    private static double deviance(int[] y,double[] mu,double theta) {
        double d=0;
        for (int i=0;i<y.length;i++) {
            double observed=y[i],delta=observed-mu[i];
            double first=observed==0?0:observed*Math.log(observed/mu[i]);
            d+=first-(Double.isInfinite(theta)?delta:(observed+theta)*Math.log1p(delta/(theta+mu[i])));
        }
        return 2*d;
    }

    private static double logLikelihood(int[] y,double[] mu,double theta) {
        double s=0;
        for (int i=0;i<y.length;i++) s+=NegBinomial.density_mu(y[i],theta,mu[i],true);
        return s;
    }

    private static Size dispersion(int[] y,double[] mu) {
        double moment=0;
        int high=0;
        for (int i=0;i<y.length;i++) {
            double delta=y[i]/mu[i]-1;
            moment+=delta*delta;
            high=Math.max(high,y[i]);
        }
        double theta=y.length/moment;
        if (!Double.isFinite(theta)) throw new IllegalArgumentException("unidentifiable negative-binomial size");
        int cached=Math.min(high,Math.min(100000,4*y.length));
        double[] digammaDiff=new double[cached+1],trigammaDiff=new double[cached+1];
        for (int iter=1;iter<LIMIT;iter++) {
            theta=Math.abs(theta);
            if (!(theta>0)) throw new IllegalArgumentException("zero negative-binomial size");
            for (int j=1;j<=cached;j++) {
                double inv=1/(theta+j-1);
                digammaDiff[j]=digammaDiff[j-1]+inv;
                trigammaDiff[j]=trigammaDiff[j-1]+inv*inv;
            }
            double score=0,info=0;
            for (int i=0;i<y.length;i++) {
                double denom=mu[i]+theta;
                double ds=y[i]<=cached?digammaDiff[y[i]]:Gamma.digamma(theta+y[i])-Gamma.digamma(theta);
                double ts=y[i]<=cached?trigammaDiff[y[i]]:Gamma.trigamma(theta)-Gamma.trigamma(theta+y[i]);
                score+=ds-Math.log1p(mu[i]/theta)+(mu[i]-y[i])/denom;
                info+=ts-1/theta+2/denom-(y[i]+theta)/(denom*denom);
            }
            double step=score/info;
            if (!Double.isFinite(step)) throw new IllegalArgumentException("nonfinite size-score update");
            theta+=step;
            if (Math.abs(step)<=Math.pow(Math.ulp(1.0),0.25)) {
                if (!(theta>0)) throw new IllegalArgumentException("negative-binomial size reached zero");
                return new Size(theta,false);
            }
        }
        if (!(theta>0 && Double.isFinite(theta))) throw new IllegalArgumentException("invalid negative-binomial size");
        return new Size(theta,true);
    }
}
