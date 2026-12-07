/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
 * COAST-SS algorithm from AllelicSeries, copyright 2022 insitro, BSD-3-Clause.
 * See META-INF/LICENSE-AllelicSeries.txt.
 */
package org.jlinalg.cli;

import java.util.Arrays;
import jdistlib.Gamma;
import jdistlib.math.Integrate;
import org.jlinalg.genetics.PopsEigenvalues;
import org.jlinalg.genetics.AllelicSeries0112;

/** ASKATSS and the seven-rho calibration used in the two reviewed CRAN releases. */
final class AllelicSeriesSkat {
    static final double[] RHO = {0, .1*.1, .2*.2, .3*.3, .5*.5, .5, .999};
    private static final double QUAD_TOL = Math.pow(Math.ulp(1.0), .25);
    record Rho(double rho, double score, double mean, double sd, double df,
               double liuP, double selectedP, boolean daviesUsed, double criticalScore) {}
    record Fit(double p, Rho[] grid, String integration, boolean capped, boolean adjustedCovariance) {}
    private record Optimal(double mean, double variance, double remaining, double df, double[] eigen, double[] tau) {}
    private AllelicSeriesSkat() {}

    static Fit test(int[] anno, double[] beta, double[] se, double[] maf, double[][] ld, double[] weights, double eps) {
        int n = beta.length;
        if (n == 1) throw new ArithmeticException("Original single-variant rho kernels have incompatible dimensions");
        double[] invSe = new double[n], u = new double[n];
        double sumU = 0, sumU2 = 0;
        for (int i=0; i<n; i++) {
            double freq = maf == null ? 0 : maf[i];
            double variance = freq*(1-freq);
            double weight = Math.sqrt(weights[anno[i]-1] / (variance==0 ? 1 : variance));
            double scaledSe = se[i]/weight;
            invSe[i] = 1/scaledSe;
            u[i] = invSe[i]*(beta[i]/weight/scaledSe);
            if (!Double.isFinite(u[i])) throw new ArithmeticException("Nonfinite ASKAT score after annotation and frequency weighting");
            sumU += u[i];
            sumU2 += u[i]*u[i];
        }
        double[][] cov = new double[n][n];
        if (ld == null) {
            for (int i=0; i<n; i++) cov[i][i] = invSe[i]*invSe[i];
        } else {
            for (int i=0; i<n; i++)
                for (int j=0; j<n; j++) cov[i][j] = (invSe[i]*invSe[j])*ld[i][j];
        }
        boolean adjusted = ld != null && !AllelicSeries0112.isPositiveDefinite(cov,false,1e-8);
        if (adjusted) for (int i=0; i<n; i++) cov[i][i] += eps;
        double[] rowSums = new double[n];
        for (int i=0; i<n; i++) for (double x : cov[i]) rowSums[i] += x;
        double total = Arrays.stream(rowSums).sum();
        Rho[] grid = new Rho[RHO.length];
        double best = 1;
        for (int k=0; k<grid.length; k++) {
            double rho=RHO[k], score=(1-rho)*sumU2 + rho*sumU*sumU;
            // The equicorrelation square root is aI+b11'. Its product with cov has
            // the same eigenvalues as the original Cholesky sandwich.
            double a=Math.sqrt(1-rho), b=(Math.sqrt(1+(n-1)*rho)-a)/n;
            double[][] kernel=new double[n][n];
            for (int i=0; i<n; i++) for (int j=0; j<=i; j++)
                kernel[i][j]=kernel[j][i]=a*a*cov[i][j]+a*b*(rowSums[i]+rowSums[j])+b*b*total;
            double[] eigen=PopsEigenvalues.values(kernel);
            double threshold = Arrays.stream(eigen).filter(z -> z>=0).average().orElseThrow()/100000;
            eigen=Arrays.stream(eigen).filter(z -> z>threshold).toArray();
            grid[k]=perRho(rho,score,eigen);
            best=Math.min(best,grid[k].selectedP);
        }
        for (int k=0; k<grid.length; k++) {
            Rho r=grid[k];
            double q=Gamma.quantile(best,r.df/2,2,false,false);
            double critical=(q-r.df)/Math.sqrt(2*r.df)*r.sd + r.mean;
            grid[k]=new Rho(r.rho,r.score,r.mean,r.sd,r.df,r.liuP,r.selectedP,r.daviesUsed,critical);
        }
        Optimal opt=optimal(cov,rowSums,total);
        double integrated=integral(opt,grid,true);
        String method="Davies";
        if (!Double.isFinite(integrated) || integrated>=1) {
            integrated=integral(opt,grid,false);
            method="Liu";
        }
        if (!Double.isFinite(integrated)) throw new ArithmeticException("SKAT-O conditional integration failed in both original branches");
        double p=1-integrated, cap=RHO.length*best;
        boolean capped=cap<p;
        p=Math.min(p,cap);
        if (!(p>=0 && p<=1)) throw new ArithmeticException("Invalid SKAT-O tail probability "+p);
        return new Fit(p,grid,method,capped,adjusted);
    }

    private static Rho perRho(double rho, double score, double[] eigen) {
        if (eigen.length==0) throw new ArithmeticException("No retained eigenvalue in the ASKAT kernel");
        double m1=0,m2=0,m3=0,m4=0;
        for (double x:eigen) { double x2=x*x; m1+=x; m2+=x2; m3+=x2*x; m4+=x2*x2; }
        double skew=m3/Math.pow(m2,1.5), kurt=m4/(m2*m2);
        double df;
        if (skew*skew>kurt) {
            double a=1/(skew-Math.sqrt(skew*skew-kurt)), a2=a*a;
            df=a2-2*(skew*a*a2-a2);
        } else df=1/kurt;
        double sd=Math.sqrt(2*m2);
        double liu=Gamma.cumulative((score-m1)/sd*Math.sqrt(2*df)+df,df/2,2,false,false);
        double davies=davies(score,eigen);
        double chosen=Double.isNaN(davies)?liu:davies;
        if (!(chosen>=0 && chosen<=1)) throw new ArithmeticException("Invalid per-rho mixture tail probability");
        return new Rho(rho,score,m1,sd,df,liu,chosen,Double.isFinite(davies),Double.NaN);
    }

    private static Optimal optimal(double[][] cov,double[] sums,double total) {
        int n=cov.length;
        double meanSquare=total/((double)n*n);
        double[] coef=new double[n];
        double coefSquares=0;
        for (int i=0; i<n; i++) {
            coef[i]=sums[i]/(n*meanSquare);
            coefSquares+=coef[i]*coef[i];
        }
        double remaining=0;
        double[][] projected=new double[n][n];
        for (int i=0; i<n; i++) for (int j=0; j<n; j++) {
            double removed=coef[i]*coef[j]*meanSquare;
            projected[i][j]=cov[i][j]-removed;
            remaining+=4*removed*projected[i][j];
        }
        double[] eigen=PopsEigenvalues.values(projected), tau=new double[RHO.length];
        double sum=0,squares=0,fourth=0;
        for (double x:eigen) { sum+=x; squares+=x*x; fourth+=x*x*x*x; }
        for (int i=0; i<tau.length; i++) tau[i]=((double)n*n*RHO[i]+coefSquares*(1-RHO[i]))*meanSquare;
        return new Optimal(sum,2*squares+remaining,remaining,squares*squares/fourth,eigen,tau);
    }

    private static double integral(Optimal opt,Rho[] grid,boolean useDavies) {
        var result=Integrate.integrate(x -> {
            double q=Double.POSITIVE_INFINITY;
            for (int i=0; i<grid.length; i++)
                q=Math.min(q,(grid[i].criticalScore-x*opt.tau[i])/(1-RHO[i]));
            double cdf;
            if (useDavies) {
                if (q>opt.mean*1e4) cdf=1;
                else {
                    double scale=Math.sqrt(opt.variance-opt.remaining)/Math.sqrt(opt.variance);
                    double upper=davies((q-opt.mean)*scale+opt.mean,opt.eigen);
                    cdf=1-Math.min(upper,1);
                }
            } else {
                double stat=(q-opt.mean)/Math.sqrt(opt.variance)*Math.sqrt(2*opt.df)+opt.df;
                cdf=Gamma.cumulative(stat,opt.df/2,2,true,false);
            }
            return cdf*Gamma.density(x,.5,2,false);
        },0,40,QUAD_TOL,QUAD_TOL,2000);
        return result.isSuccess()?result.result:Double.NaN;
    }

    private static double davies(double q,double[] eigen) {
        if (!Double.isFinite(q)) return Double.NaN;
        try {
            double p=SeakNativeDavies.survival(q,eigen,10000,1e-8);
            return p>0 ? p : Double.NaN;
        } catch (ArithmeticException failed) { return Double.NaN; }
    }
}
