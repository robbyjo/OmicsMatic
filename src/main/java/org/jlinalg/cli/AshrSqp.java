/* SPDX-License-Identifier: GPL-3.0-or-later
 * Algorithm based on mixsqp 0.3-54. Its MIT notice is in META-INF/LICENSE-mixsqp.txt in the packaged JAR.
 */
package org.jlinalg.cli;

import java.util.*;
import org.apache.commons.math3.linear.*;

/** Penalized mixture-proportion SQP, with the ashr warm start and convergence controls. */
final class AshrSqp {
    record Fit(double[] weights, int iterations, int likelihoodRank, double residual) { }
    private record Derivatives(double[] gradient, double[][] hessian) { }
    private AshrSqp() { }

    static Fit fit(double[][] likelihood, int nullIndex, double prior, int maxIterations) {
        return fit(likelihood,nullIndex,prior,maxIterations,20,1e-6);
    }

    /** Default mixsqp 0.3-54 settings used by susieR without an ashr prior. */
    static Fit unpenalized(double[][] likelihood, int maxIterations) {
        return fit(likelihood,0,1,maxIterations,10,1e-8);
    }

    private static Fit fit(double[][] likelihood, int nullIndex, double prior, int maxIterations,
                           int warmup, double epsilon) {
        int n = likelihood.length, k = likelihood[0].length;
        if (k == 1) return new Fit(new double[]{1},0,1,0);
        double extra = prior-1;
        double[][] rows = new double[n + (extra>0 ? 1 : 0)][];
        double[] sampleWeights = new double[rows.length];
        int pos = 0;
        if (extra > 0) {
            rows[0] = new double[k]; rows[0][nullIndex] = 1;
            sampleWeights[0] = extra / (extra+n); pos++;
        }
        for (double[] row : likelihood) {
            rows[pos] = row; sampleWeights[pos++] = 1 / (extra+n);
        }
        int rank = truncate(rows);
        double eps = epsilon;
        for (double[] row : rows)
            for (double v : row) eps = Math.max(eps,epsilon-v);
        double[] x = new double[k]; Arrays.fill(x,1.0/k);
        for (int iter=0; iter<warmup; iter++) x = em(rows,sampleWeights,x);
        double residual = Double.POSITIVE_INFINITY;
        for (int iter=1; iter<=maxIterations; iter++) {
            x = em(rows,sampleWeights,x);
            for (int j=0; j<k; j++) if (x[j]<=1e-8) x[j]=0;
            Derivatives d = derivatives(rows,sampleWeights,x,eps);
            double min = Double.POSITIVE_INFINITY;
            for (int j=0; j<k; j++) if (x[j]>0) min=Math.min(min,1+d.gradient[j]);
            residual = -min;
            if (min >= -1e-8) {
                // A step on a nearly singular Hessian can eliminate a component that has a
                // feasible descent direction. Check the inactive coordinates before stopping.
                int enter=-1;
                for (int j=0;j<k;j++) if (x[j]==0 && 1+d.gradient[j]<-1e-8 &&
                        (enter<0 || d.gradient[j]<d.gradient[enter])) enter=j;
                if (enter>=0) {
                    x[enter]=1e-4;
                    continue;
                }
                double sum=Arrays.stream(x).sum();
                for (int j=0; j<k; j++) x[j]/=sum;
                return new Fit(x,iter,rank,residual);
            }
            double[] linear = new double[k];
            for (int j=0; j<k; j++) linear[j] = 1 + d.gradient[j] - dot(d.hessian[j],x);
            double[] y = quadratic(d.hessian,linear,x);
            x = lineSearch(rows,sampleWeights,x,y,d.gradient,eps);
        }
        throw new IllegalArgumentException("Mixture SQP failed to converge after " + maxIterations
                + " iterations (dual residual " + residual + "). Increase --max-iterations or inspect the likelihood grid.");
    }

    /** IRLBA can return a short SVD only before requesting half the smaller dimension.
     * Use its absolute singular-value cutoff. The full matrix is retained on fallback. */
    private static int truncate(double[][] rows) {
        int m = rows[0].length, n=rows.length, size=Math.min(n,m);
        if (m<=4 || size<=4) return size;
        var svd = new SingularValueDecomposition(new Array2DRowRealMatrix(rows,false));
        double[] d=svd.getSingularValues();
        int requested=2;
        while (requested < size/2.0 && d[requested-1]>=1e-6) requested*=2;
        if (requested>=size/2.0) return size;
        int rank=0;
        while (rank<requested && d[rank]>1e-6) rank++;
        rank=Math.max(2,rank);
        if (rank>=m) return size;
        RealMatrix u=svd.getU(), v=svd.getV();
        for (int i=0; i<n; i++) {
            double[] reconstructed = new double[m];
            for (int p=0; p<rank; p++) {
                double factor=u.getEntry(i,p)*d[p];
                for (int j=0;j<m;j++) reconstructed[j]+=factor*v.getEntry(j,p);
            }
            rows[i]=reconstructed;
        }
        return rank;
    }

    private static double[] em(double[][] rows, double[] w, double[] x) {
        int k=x.length; double[] next=new double[k], r=new double[k];
        for (int i=0;i<rows.length;i++) {
            double max=0;
            for (int j=0;j<k;j++) {
                r[j]=rows[i][j]*(x[j]+1e-15);
                max=Math.max(max,r[j]);
            }
            if (!(max>0)) throw new IllegalArgumentException("Mixture likelihood has an empty row");
            double sum=0;
            for (int j=0;j<k;j++) { r[j]=r[j]/max+1e-15; sum+=r[j]; }
            for (int j=0;j<k;j++) next[j]+=w[i]*r[j]/sum;
        }
        return next;
    }

    private static Derivatives derivatives(double[][] rows, double[] w, double[] x, double eps) {
        int k=x.length; double[] g=new double[k]; double[][] h=new double[k][k];
        for (int i=0;i<rows.length;i++) {
            double[] row=rows[i]; double u=dot(row,x)+eps;
            if (!(u>0)) throw new IllegalArgumentException("Nonpositive SQP likelihood");
            for (int j=0;j<k;j++) {
                double v=w[i]*row[j]/u;
                g[j]-=v; double scale=v/u;
                for (int l=0;l<=j;l++) h[j][l]+=scale*row[l];
            }
        }
        for (int j=0;j<k;j++) for (int l=0;l<j;l++) h[l][j]=h[j][l];
        return new Derivatives(g,h);
    }

    private static double[] quadratic(double[][] h, double[] linear, double[] x) {
        int k=x.length; double[] y=x.clone(); boolean[] active=new boolean[k];
        for (int j=0;j<k;j++) active[j]=y[j]>0;
        for (int iter=0;iter<Math.min(20,k+1);iter++) {
            int[] indices=new int[k]; int count=0;
            for (int j=0;j<k;j++) { if (active[j]) indices[count++]=j; else y[j]=0; }
            double[] b=new double[count]; double[][] a=new double[count][count];
            for (int i=0;i<count;i++) {
                int j=indices[i]; b[i]=-linear[j]-dot(h[j],y);
                for (int l=0;l<count;l++) a[i][l]=h[j][indices[l]];
            }
            double[] reduced=solve(a,b), p=new double[k]; double norm=0;
            for (int i=0;i<count;i++) { p[indices[i]]=reduced[i]; norm=Math.max(norm,Math.abs(reduced[i])); }
            if (norm<=1e-14) {
                double min=-1e-10; int add=-1;
                for (int j=0;j<k;j++) if (!active[j]) {
                    double v=linear[j]+dot(h[j],y);
                    if (v<min) { min=v; add=j; }
                }
                if (add<0) break;
                active[add]=true;
            } else {
                int drop=-1; double step=1;
                for (int j=0;j<k;j++) if (p[j]<0 && -y[j]/p[j]<step) { step=-y[j]/p[j]; drop=j; }
                for (int j=0;j<k;j++) y[j]=Math.max(0,y[j]+step*p[j]);
                if (drop>=0 && count>1) { y[drop]=0; active[drop]=false; }
            }
        }
        return y;
    }

    private static double[] solve(double[][] h, double[] b) {
        int k=b.length;
        double min=Double.POSITIVE_INFINITY;
        for (int i=0;i<k;i++) min=Math.min(min,h[i][i]);
        double perturb=Math.max(0,1e-15-min);
        while (perturb<1e15) {
            var a = new Array2DRowRealMatrix(h,true);
            for (int i=0;i<k;i++) a.addToEntry(i,i,perturb);
            try {
                var solver = new CholeskyDecomposition(a,1e-12,0).getSolver();
                return solver.solve(new ArrayRealVector(b,false)).toArray();
            } catch (NonPositiveDefiniteMatrixException e) {
                perturb=perturb==0 ? 1e-15 : 10*perturb;
            }
        }
        throw new IllegalArgumentException("SQP Hessian could not be regularized");
    }

    private static double[] lineSearch(double[][] rows, double[] w, double[] x, double[] y, double[] g, double eps) {
        double old=objective(rows,w,x,eps), slope=0, step=1;
        for (int j=0;j<x.length;j++) slope+=(y[j]-x[j])*(1+g[j]);
        double[] candidate=new double[x.length];
        while (true) {
            for (int j=0;j<x.length;j++) candidate[j]=step*y[j]+(1-step)*x[j];
            if (objective(rows,w,candidate,eps)<=old+0.01*step*slope || step<=1e-8) return candidate;
            step=Math.max(1e-8,0.75*step);
        }
    }

    private static double objective(double[][] rows,double[] w,double[] x,double eps) {
        double f=Arrays.stream(x).sum();
        for (int i=0;i<rows.length;i++) f-=w[i]*Math.log(dot(rows[i],x)+eps);
        return f;
    }
    private static double dot(double[] a,double[] b) {
        double sum=0; for (int i=0;i<a.length;i++) sum+=a[i]*b[i]; return sum;
    }
}
