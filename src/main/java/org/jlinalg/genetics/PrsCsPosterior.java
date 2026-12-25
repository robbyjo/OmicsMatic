/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.Arrays;
import java.util.List;
import java.util.concurrent.CancellationException;
import org.netlib.blas.Dgemm;
import org.netlib.blas.Dtrsv;
import org.netlib.lapack.Dgesvd;
import org.netlib.lapack.Dpotrf;
import org.netlib.util.intW;

/** Single-population PRS-CS Gibbs updates, following getian107/PRScs fbc9ec0.
 * Inputs are reference-ordered standardized marginals and allele-aligned LD.
 * Each invocation represents one chromosome and starts its own seeded stream. */
public final class PrsCsPosterior {
    private PrsCsPosterior() { }

    /** Null phi selects automatic shrinkage. Fixed phi must be positive. */
    public record Settings(long sampleSize, double a, double b, Double phi,
                           int iterations, int burnin, int thin, long seed) {
        public Settings {
            if (sampleSize<1 || sampleSize>9007199254740991L || seed<0 || seed>4294967295L)
                throw new IllegalArgumentException("Invalid sample size or PRS-CS seed");
            positive(a,"a");
            positive(b,"b");
            if (phi!=null) positive(phi,"phi");
            if (iterations>1_000_000) throw new IllegalArgumentException("Too many PRS-CS iterations");
            PrsCsMath.retainedSamples(iterations,burnin,thin);
        }

        public int retained() { return PrsCsMath.retainedSamples(iterations,burnin,thin); }
    }

    /** Caller-owned standardized posterior arrays. Draws are marker by retained
     * iteration, or null when the caller requested only posterior means. */
    public record Fit(double[] mean, double[][] draws, double[] psi,
                      double meanSigma, double meanPhi, int retained) { }

    public static Fit fit(List<double[][]> blocks, double[] marginals, Settings settings,
                          boolean storeDraws) {
        return fit(blocks,marginals,settings,storeDraws,()->{});
    }

    /** The callback may throw to stop the calculation at a block boundary. */
    public static Fit fit(List<double[][]> blocks, double[] marginals, Settings settings,
                          boolean storeDraws, Runnable checkpoint) {
        int p=marginals.length, kept=settings.retained();
        if (p==0) throw new IllegalArgumentException("No PRS-CS model variants");
        for (double x:marginals) finite(x,"marginal effect");
        var matrices=new double[blocks.size()][];
        int largest=0, total=0;
        for (int k=0; k<blocks.size(); k++) {
            check(checkpoint);
            var block=blocks.get(k);
            if (block.length<1 || block.length>p-total)
                throw new IllegalArgumentException("Incorrect PRS-CS block dimensions");
            matrices[k]=project(block);
            largest=Math.max(largest,matrices[k].length);
            total+=block.length;
        }
        if (total!=p) throw new IllegalArgumentException("LD blocks do not cover all marginals");
        var rng=new PrsCsRandom(settings.seed());
        final double n=settings.sampleSize();
        double sigma=1, phi=settings.phi()==null ? 1 : settings.phi();
        double avgSigma=0, avgPhi=0;
        double[] beta=new double[p], psi=new double[p], delta=new double[p];
        double[] mean=new double[p], avgPsi=new double[p], upper=new double[largest];
        double[][] draws=storeDraws ? new double[p][kept] : null;
        Arrays.fill(psi,1);
        int saved=0;
        for (int iteration=1; iteration<=settings.iterations(); iteration++) {
            double quad=0, scale=Math.sqrt(sigma/n);
            int start=0;
            for (int k=0; k<blocks.size(); k++) {
                check(checkpoint);
                int size=blocks.get(k).length;
                quad+=update(matrices[k],upper,size,start,psi,marginals,beta,scale,rng);
                start+=size;
            }
            double cross=0, penalty=0;
            for (int j=0; j<p; j++) {
                cross+=beta[j]*marginals[j];
                penalty+=beta[j]*beta[j]/psi[j];
            }
            double err=positive(Math.max(n/2*(1-2*cross+quad),n/2*penalty),"residual scale");
            sigma=positive(1/rng.gamma((n+p)/2,1/err),"sigma");
            // Draw the complete gamma vector before sampling any local shrinkage.
            double sum=0;
            for (int j=0; j<p; j++) {
                delta[j]=rng.gamma(settings.a()+settings.b(),1/(psi[j]+phi));
                sum+=delta[j];
            }
            for (int j=0; j<p; j++) {
                if ((j&4095)==0) check(checkpoint);
                double local=rng.gig(settings.a()-.5,2*delta[j],n*(beta[j]*beta[j])/sigma);
                psi[j]=Math.min(1,positive(local,"local shrinkage"));
            }
            if (settings.phi()==null) {
                double w=rng.gamma(1,1/(phi+1));
                phi=rng.gamma(p*settings.b()+.5,1/(sum+w));
            }
            if (iteration>settings.burnin() && iteration%settings.thin()==0) {
                for (int j=0; j<p; j++) {
                    mean[j]+=beta[j]/kept;
                    avgPsi[j]+=psi[j]/kept;
                    if (storeDraws) draws[j][saved]=beta[j];
                }
                avgSigma+=sigma/kept;
                avgPhi+=phi/kept;
                saved++;
            }
        }
        if (saved!=kept) throw new IllegalStateException("Inconsistent retained draw count");
        for (int j=0; j<p; j++) {
            finite(mean[j],"posterior mean");
            positive(avgPsi[j],"mean local shrinkage");
        }
        return new Fit(mean,draws,avgPsi,positive(avgSigma,"mean sigma"),positive(avgPhi,"mean phi"),saved);
    }

    // The PRS-CS parser computes (R + V diag(s) V^T) / 2 directly, without renormalizing.
    static double[] project(double[][] block) {
        int n=block.length;
        int cells=Math.multiplyExact(n,n);
        if (n==0) throw new IllegalArgumentException("Empty LD block");
        var a=new double[cells];
        for (int i=0; i<n; i++) {
            if (block[i].length!=n) throw new IllegalArgumentException("Non-square LD block");
            for (int j=0; j<n; j++) a[i+n*j]=finite(block[i][j],"raw LD");
        }
        var vt=new double[cells];
        var s=new double[n];
        var work=new double[Math.multiplyExact(80,n)];
        var info=new intW(0);
        Dgesvd.dgesvd("N","A",n,n,a,0,n,s,0,new double[1],0,1,vt,0,n,work,0,work.length,info);
        if (info.val!=0) throw new ArithmeticException("LD SVD failed with info "+info.val);
        var result=new double[cells];
        for (int j=0; j<n; j++) for (int i=0; i<n; i++) {
            a[i+j*n]=s[i]*vt[i+j*n];
            result[i+j*n]=block[i][j];
        }
        Dgemm.dgemm("T","N",n,n,n,.5,vt,0,n,a,0,n,.5,result,0,n);
        for (double x:result) finite(x,"adjusted LD");
        return result;
    }

    private static double update(double[] r, double[] upper, int n, int first, double[] psi,
            double[] marginal, double[] beta, double scale, PrsCsRandom rng) {
        System.arraycopy(r,0,upper,0,r.length);
        for (int i=0; i<n; i++) upper[i*(n+1)]+=positive(1/psi[first+i],"inverse local shrinkage");
        var info=new intW(0);
        Dpotrf.dpotrf("U",n,upper,0,n,info);
        if (info.val!=0) throw new ArithmeticException("PRS-CS precision factorization failed at marker "
                +(first+1)+" with info "+info.val);
        System.arraycopy(marginal,first,beta,first,n);
        Dtrsv.dtrsv("U","T","N",n,upper,0,n,beta,first,1);
        for (int i=first; i<first+n; i++) beta[i]+=scale*rng.normal();
        Dtrsv.dtrsv("U","N","N",n,upper,0,n,beta,first,1);
        double quad=0;
        for (int j=0; j<n; j++) {
            double value=0;
            for (int i=0; i<n; i++) {
                double entry=r[i+n*j];
                if (i==j) entry+=1/psi[first+i];
                value+=beta[first+i]*entry;
            }
            quad+=value*beta[first+j];
        }
        return finite(quad,"precision quadratic form");
    }

    private static void check(Runnable checkpoint) {
        if (Thread.currentThread().isInterrupted()) throw new CancellationException("PRS-CS interrupted");
        checkpoint.run();
    }
    private static double positive(double x, String what) {
        if (!(x>0) || !Double.isFinite(x)) throw new IllegalArgumentException("Invalid PRS-CS "+what);
        return x;
    }
    private static double finite(double x, String what) {
        if (!Double.isFinite(x)) throw new ArithmeticException("Non-finite PRS-CS "+what);
        return x;
    }
}
