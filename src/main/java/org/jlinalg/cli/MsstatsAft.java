/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;

/**
 * Left-censored Gaussian regression for MSstats 4.8.7, light label, fixed
 * feature and run effects. Matches survival::survreg's two-stage initialization.
 * Sparse indicator rows avoid constructing a dense observation-by-term design.
 */
final class MsstatsAft {
    private static final double HALF_LOG_2PI = .5*Math.log(2*Math.PI);
    private final double[][] y;
    private final boolean[][] censored;
    private final int nf, nr;
    private int iterations;

    record Fit(double scale,int iterations,boolean converged) {}
    private boolean converged=true;

    private MsstatsAft(double[][] y,boolean[][] censored) {
        this.y=y;
        this.censored=censored;
        nr=y.length;
        nf=y[0].length;
    }

    static Fit impute(double[][] values,boolean[][] censored) throws IOException {
        return impute(values,censored,false);
    }

    static Fit impute(double[][] values,boolean[][] censored,boolean retainLast) throws IOException {
        return new MsstatsAft(values,censored).fit(retainLast);
    }

    private Fit fit(boolean retainLast) throws IOException {
        int terms=nf+nr-1;
        if (terms>3000 || 24L*(terms+1)*(terms+1)>Runtime.getRuntime().maxMemory()/3)
            throw new IOException("AFT fit exceeds dense coefficient capacity. Use the original msstats dda command");
        double mean=0, ss=0;
        int n=0;
        for (var row:y) for (double v:row) {
            double delta=v-mean;
            mean+=delta/++n;
            ss+=delta*(v-mean);
        }
        if (!(ss>0)) throw new IOException("AFT has no measurable variance");
        double start=.5*Math.log(4*ss/n);
        double[] intercept=optimize(initialize(1,start),20,false);
        double[] beta=optimize(initialize(terms,intercept[1]),30,retainLast);
        for (int r=0;r<nr;r++) for (int f=0;f<nf;f++) {
            if (censored[r][f]) y[r][f]=location(beta,r,f);
        }
        return new Fit(Math.exp(beta[terms]),iterations,converged);
    }

    private double location(double[] beta,int run,int feature) {
        if (beta.length==2) return beta[0];
        return beta[0]+(feature==0 ? 0 : beta[feature])+(run==0 ? 0 : beta[nf+run-1]);
    }

    // Intercept, then nonreference feature and run dummies.
    private int design(int[] index,int p,int r,int f) {
        int used=1;
        if (p>1) {
            if (f>0) index[used++]=f;
            if (r>0) index[used++]=nf+r-1;
        }
        return used;
    }

    private double[] initialize(int p,double logScale) throws IOException {
        double[][] gram=new double[p][p];
        double[] rhs=new double[p];
        double offset=Math.exp(logScale)*Math.sqrt(2/Math.PI);
        int[] idx=new int[3];
        for (int r=0;r<nr;r++) for (int f=0;f<nf;f++) {
            int used=design(idx,p,r,f);
            double w=censored[r][f] ? 2/Math.PI : 1;
            double z=y[r][f]*w-(censored[r][f] ? offset : 0);
            for (int j=0;j<used;j++) {
                rhs[idx[j]]+=z;
                for (int k=0;k<=j;k++) gram[idx[j]][idx[k]]+=w;
            }
        }
        if (!solve(gram,rhs)) throw new IOException("Singular AFT initialization. Check feature and run coverage");
        double[] beta=Arrays.copyOf(rhs,p+1);
        beta[p]=logScale;
        return beta;
    }

    private record Step(double likelihood,double[] score,double[][] information,double[][] outer) {}

    private Step evaluate(double[] beta) {
        int p=beta.length-1;
        double sigma=Math.exp(beta[p]), ll=0;
        double[] gradient=new double[p+1];
        double[][] h=new double[p+1][p+1], outer=new double[p+1][p+1];
        int[] idx=new int[3];
        for (int r=0;r<nr;r++) for (int f=0;f<nf;f++) {
            double z=(y[r][f]-location(beta,r,f))/sigma;
            double a=z, b=1;
            double logDensity=-HALF_LOG_2PI-.5*z*z;
            if (censored[r][f]) {
                double logPhi=jdistlib.Normal.cumulative(z,0,1,true,true);
                ll+=logPhi;
                double mills=Math.exp(logDensity-logPhi);
                a=-mills;
                b=mills*(z+mills);
            } else {
                ll+=logDensity-beta[p];
            }
            double g=a/sigma, scaleScore=z*a-(censored[r][f] ? 0 : 1);
            double curvature=b/(sigma*sigma), mixed=(a+z*b)/sigma;
            int used=design(idx,p,r,f);
            for (int j=0;j<used;j++) {
                int u=idx[j];
                gradient[u]+=g;
                for (int k=0;k<=j;k++) {
                    h[u][idx[k]]+=curvature;
                    outer[u][idx[k]]+=g*g;
                }
                h[p][u]+=mixed;
                outer[p][u]+=g*scaleScore;
            }
            gradient[p]+=scaleScore;
            h[p][p]+=z*(a+z*b);
            outer[p][p]+=scaleScore*scaleScore;
        }
        return new Step(ll,gradient,h,outer);
    }

    private double[] optimize(double[] current,int limit,boolean retainLast) throws IOException {
        int p=current.length-1;
        Step state=evaluate(current);
        double[] candidate=current.clone();
        boolean retry=false;
        for (int i=1;i<=limit+(retainLast ? 1 : 0);i++) {
            if (!retry) {
                double[] step=state.score;
                if (!solve(state.information,step) && !solve(state.outer,step))
                    throw new IOException("AFT information is singular. Check missingness and feature overlap");
                for (int k=0;k<=p;k++) candidate[k]=current[k]+step[k];
            }
            Step next=evaluate(candidate);
            double old=state.likelihood, value=next.likelihood;
            // survival::survreg6 evaluates the next proposed step before checking the
            // iteration cap. Only retain a finite nondecreasing proposal for artMS
            // reference output. Never reclassify an exhausted fit as converged.
            if (i>limit) {
                if (retry || !Double.isFinite(value) || value<old) break;
                converged=false;
                iterations=limit;
                return candidate;
            }
            if (Double.isFinite(value) && !retry &&
                    (Math.abs(value-old)<=1e-9 || Math.abs(1-old/value)<=1e-9)) {
                iterations=i;
                return candidate;
            }
            if (!Double.isFinite(value) || value<old) {
                for (int k=0;k<=p;k++) candidate[k]=(candidate[k]+2*current[k])/3;
                if (!retry) candidate[p]=Math.max(current[p]-1.1,candidate[p]);
                retry=true;
            } else {
                System.arraycopy(candidate,0,current,0,current.length);
                state=next;
                retry=false;
            }
        }
        throw new IOException("AFT did not converge. Check measurements and use the original msstats dda fit for review");
    }

    // In-place LDL' on the lower triangle. Do not change the RHS if the
    // observed information needs to be replaced by the score outer product.
    private static boolean solve(double[][] a,double[] rhs) {
        int p=rhs.length;
        double largest=0;
        for (int i=0;i<p;i++) largest=Math.max(largest,a[i][i]);
        for (int i=0;i<p;i++) {
            double pivot=a[i][i];
            if (!Double.isFinite(pivot) || !(pivot>largest*1e-10)) return false;
            for (int j=i+1;j<p;j++) {
                double multiplier=a[j][i]/pivot;
                if (multiplier==0) continue;
                for (int k=j;k<p;k++) a[k][j]-=multiplier*a[k][i];
                a[j][i]=multiplier;
            }
        }
        for (int i=0;i<p;i++) for (int j=0;j<i;j++) rhs[i]-=a[i][j]*rhs[j];
        for (int i=p-1;i>=0;i--) {
            rhs[i]/=a[i][i];
            for (int j=i+1;j<p;j++) rhs[i]-=a[j][i]*rhs[j];
        }
        return true;
    }
}
