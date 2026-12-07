/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import jdistlib.Cauchy;
import jdistlib.ChiSquare;
import jdistlib.Normal;
import jdistlib.T;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.EigenDecomposition;
import org.jlinalg.settest.MetaSaigeCct;

import java.util.Arrays;

/** STAAR 0.9.6 score-space implementation of STAAR_O and STAAR_O_SMMAT.
 * Inputs are minor-allele scores and their full null covariance, including phenotype dispersion. */
final class StaarScoreTest {
    private StaarScoreTest() {}
    static final String SOURCE = "2f67fafec591a45e81a54eca24564b09ce90e252";
    static final String[] TEST = {"SKAT","Burden","ACAT-V"};
    static final String[] BETA = {"1,25","1,1"};
    record Result(double skat, double burden, double acatV, boolean momentFallback) {}
    record Weights(double[] skat, double[] burden, double[] acat) {}

    /** A null PHRED column requests the unannotated, MAF-only baseline. */
    static Weights weights(double[] maf, double[] phred, int beta) {
        int n = maf.length;
        double[] sk = new double[n], b = new double[n], a = new double[n];
        for (int i = 0; i < n; i++) {
            double f = maf[i];
            double rank = phred == null ? 1 : 1 - Math.pow(10, -phred[i] / 10);
            double w = beta == 0 ? 25 * Math.pow(1-f, 24) : 1;
            b[i] = rank * w;
            sk[i] = Math.sqrt(rank) * w;
            // Divide squared beta weights by the squared Beta(1/2,1/2) density.
            a[i] = rank * w * w * (Math.PI * Math.PI * f * (1-f));
        }
        return new Weights(sk,b,a);
    }

    /** Residual df is n - rank(X) for unrelated Gaussian samples, zero for a chi-square single-marker test. */
    static Result test(double[] score, double[][] cov, int[] mac, Weights w, int gaussianDf) {
        int n = score.length;
        double[][] kernel = new double[n][n];
        double q = 0, burdenSum = 0, burdenVar = 0, rareSum = 0, rareVar = 0, rareWeight = 0;
        double[] p = new double[n], weights = new double[n];
        int rare = 0, common = 0;
        for (int i = 0; i < n; i++) {
            double u = score[i] * w.burden[i];
            burdenSum += u;
            q += score[i] * score[i] * (w.skat[i] * w.skat[i]);
            boolean collapsed = mac[i] <= 10;
            if (collapsed) {
                rare++;
                rareSum += u;
                rareWeight += w.acat[i];
            } else {
                double z2 = score[i] * score[i] / cov[i][i];
                p[common] = gaussianDf == 0 ? chi(z2)
                        : 2*T.cumulative(Math.sqrt(z2/(gaussianDf-z2)*(gaussianDf-1)), gaussianDf-1, false, false);
                weights[common++] = w.acat[i];
            }
            for (int j = 0; j < n; j++) {
                kernel[i][j] = w.skat[i] * cov[i][j] * w.skat[j];
                double v = w.burden[i] * cov[i][j] * w.burden[j];
                burdenVar += v;
                if (collapsed && mac[j] <= 10) rareVar += v;
            }
        }
        if (rare > 0) {
            p[common] = chi(rareSum*rareSum/rareVar);
            weights[common++] = rareWeight/rare;
        }
        double[] eigen = new EigenDecomposition(new Array2DRowRealMatrix(kernel,false)).getRealEigenvalues();
        Arrays.sort(eigen);
        if (eigen[0] < -1e-10*Math.max(1,eigen[n-1]))
            throw new IllegalArgumentException("Score covariance is not positive semidefinite. Check allele orientation, sample set and covariance units.");
        double[] active = eigen.clone();
        for (int i=0; i<n; i++) if (active[i]<1e-8) active[i]=0;
        double saddle = saddle(q,active);
        boolean fallback = saddle == 2;
        if (fallback) saddle = moment(q,eigen);
        return new Result(saddle, chi(burdenSum*burdenSum/burdenVar), cctCpp(p,weights,common), fallback);
    }

    private static double chi(double statistic) { return ChiSquare.cumulative(statistic,1,false,false); }

    // The compiled ACAT-V combiner accumulates in input order and requests the upper Cauchy tail directly.
    private static double cctCpp(double[] p, double[] w, int n) {
        double den=0, t=0;
        for (int i=0; i<n; i++) den+=w[i];
        for (int i=0; i<n; i++) {
            double wn=w[i]/den;
            t += p[i]<1e-16 ? (wn/p[i])/Math.PI : wn*Math.tan((0.5-p[i])*Math.PI);
        }
        return t>1e15 ? (1/t)/Math.PI : Cauchy.cumulative(t,0,1,false,false);
    }

    // The outer R function CCT uses different endpoint rules and subtracts the lower tail from one.
    static double cct(double[] p) {
        boolean one=false, zero=false;
        for (double v:p) {
            if (!Double.isFinite(v) || v<0 || v>1)
                throw new IllegalArgumentException("Undefined or invalid component P value. Check the source fit, nonzero annotation weights and score variance.");
            one |= v==1; zero |= v==0;
        }
        if (one && zero) throw new IllegalArgumentException("Original STAAR CCT cannot combine both zero and one P values");
        if (one) return 1;
        if (zero) return 0;
        return MetaSaigeCct.combine(p).pValue();
    }

    private static double moment(double q,double[] eigen) {
        double c1=0,c2=0,c4=0;
        for (double a:eigen) { double a2=a*a; c1+=a; c2+=a2; c4+=a2*a2; }
        double df=c2*c2/c4;
        return ChiSquare.cumulative((q-c1)/Math.sqrt(2*c2)*Math.sqrt(2*df)+df,df,false,false);
    }

    private static double saddle(double q,double[] eigen) {
        double max=eigen[eigen.length-1];
        if (!(max>0) || !(q>0)) throw new IllegalArgumentException("Zero kernel score or information. Check the trait, variant scores and annotation-specific weights.");
        q /= max;
        double mean=0;
        for (int i=0; i<eigen.length; i++) {eigen[i]/=max; mean+=eigen[i];}
        double lo=q>mean ? -0.01 : -eigen.length/(2*q);
        double hi=0.499995, x=0;
        if (!Double.isFinite(lo) || !Double.isFinite(q)) throw new IllegalArgumentException("Unrepresentable STAAR saddlepoint bracket");
        while (hi-lo>1e-8) {
            x=(hi+lo)/2;
            if (x==lo || x==hi) throw new IllegalArgumentException("STAAR saddlepoint root failed to converge");
            double d=0;
            for (double a:eigen) d+=a/(1-2*a*x);
            if (d==q) break;
            if (d>q) hi=x; else lo=x;
        }
        if (Math.abs(x)<1e-4) return 2;
        double logs=0, curvature=0;
        for (double a:eigen) {
            double den=1-2*a*x;
            logs+=Math.log(den);
            curvature+=a*a/(den*den);
        }
        double w=Math.copySign(Math.sqrt(2*(x*q+0.5*logs)),x);
        double v=x*Math.sqrt(2*curvature);
        return Normal.cumulative(w+Math.log(v/w)/w,0,1,false,false);
    }
}
