/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.settest;

import java.util.Arrays;
import org.apache.commons.math3.distribution.ChiSquaredDistribution;

/** Unweighted Pascal sum test conditional on a supplied SNP correlation matrix. */
public final class PascalSumStatistic {
    public record Result(double statistic, int retainedEigenvalues, double pvalue, String method, double stablePvalue, String stableMethod) {}
    private static final ChiSquaredDistribution ONE = new ChiSquaredDistribution(1);
    private PascalSumStatistic() {}

    public static Result score(double[] pvalues, double[][] correlation) {
        int n=pvalues.length;
        if (n==0 || correlation.length!=n) throw new IllegalArgumentException("Variant/LD dimensions differ");
        double q=0;
        for (int i=0;i<n;i++) {
            if (!Double.isFinite(pvalues[i]) || pvalues[i]<=0 || pvalues[i]>1)
                throw new IllegalArgumentException("SNP p-values must be in (0,1]");
            if (correlation[i].length!=n || correlation[i][i]!=1)
                throw new IllegalArgumentException("LD matrix must be square with diagonal one");
            for (int j=0;j<i;j++) {
                double x=correlation[i][j];
                if (!Double.isFinite(x)||Math.abs(x)>1||x!=correlation[j][i])
                    throw new IllegalArgumentException("LD must contain finite symmetric signed correlations in [-1,1]");
            }
            q+=snpStatistic(pvalues[i]);
        }
        double[] eigen=n==1?new double[]{1}:PascalSpectrum.eigenvalues(correlation);
        double remaining=0;
        for (int i=n-1;i>=0;i--) if (eigen[i]>0) remaining+=eigen[i];
        double cutoff=remaining/10000.0;
        int k=0;
        double[] descending=new double[n];
        while (k<n && remaining>=cutoff) {
            double value=eigen[n-1-k];
            descending[k++]=value;
            remaining-=value;
        }
        if (k==1) {
            double x=q/descending[0];
            double z=Math.sqrt(x);
            double p=x>50 ? 2*Math.exp(-(z*z)/2-Math.log(z)-0.5*Math.log(2*Math.PI)) : 1-ONE.cumulativeProbability(x);
            double stable=jdistlib.ChiSquare.cumulative(x,1,false,false);
            return new Result(q,k,p,"ONE_EIGENVALUE",stable,"exact-scaled-chi-square");
        }
        double[] retained = Arrays.copyOf(descending,k);
        PascalDavies main = new PascalDavies(retained);
        double mainP = main.probQsupx(q);
        int mainStatus = main.getIfault();
        double p = Double.NaN;
        String status = "DAVIES_BOUNDARY_UNRESOLVED";
        if (mainStatus == 0 && mainP > 1e-12) {
            p = mainP;
            status = "DAVIES_SUCCESS";
        } else if (mainStatus != 0 || mainP < 1e-12) {
            PascalFarebrother fallback = new PascalFarebrother(retained);
            double fallbackP = fallback.probQsupx(q);
            if (fallback.getIfault() == 0) {
                p = fallbackP;
                status = mainStatus == 0 ? "DAVIES_LOWPRECISION_FAREBROTHER_SUCCESS"
                                         : "DAVIES_FAIL_FAREBROTHER_SUCCESS";
            } else if (mainStatus == 0) {
                p = 1e-12;
                status = "DAVIES_LOWPRECISION_FAREBROTHER_FAIL";
            } else {
                // The original assigns the value 1 then returns false. Its score is unavailable.
                status = "DAVIES_FAIL_FAREBROTHER_FAIL";
            }
        }
        if (q == 0) return new Result(q,k,p,status,1,"zero-statistic");
        double stable = Double.NaN;
        String stableMethod = "exact-tail-unavailable";
        try {
            var tail = QuadraticFormDistribution.survival(q,retained);
            if (!tail.method().equals("lugannani-rice-saddlepoint")) {
                stable = tail.pValue();
                stableMethod = tail.method();
                if (stable == Double.MIN_VALUE) {
                    stable = Double.NaN;
                    stableMethod = "at-numerical-floor";
                }
            }
        } catch (ArithmeticException | IllegalArgumentException e) {
            // This optional independently evaluated tail must not hide a reportable Pascal result.
        }
        return new Result(q,k,p,status,stable,stableMethod);
    }

    // Pascal uses the leading normal-tail asymptote in this range. Reproduce its stopping tolerance.
    private static double snpStatistic(double p) {
        if (p>=2e-14) return ONE.inverseCumulativeProbability(1-p);
        double logTail=p/2>0?Math.log(p/2):Math.log(p)-Math.log(2);
        double previous=1;
        for (int i=0;i<100;i++) {
            double z=Math.sqrt(2*(-logTail-Math.log(Math.sqrt(2*Math.PI))-Math.log(previous)));
            if(Math.abs(z-previous)<=0.001) return z*z;
            previous=z;
        }
        throw new ArithmeticException("SNP chi-square tail transformation failed to converge");
    }
}
