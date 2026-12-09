/* SPDX-License-Identifier: GPL-3.0-or-later
 * Genotype likelihood follows genetics::LD.genotype (Gregory R. Warnes et al.).
 * Bounded optimization follows R stats/src/optimize.c, R Core Team, GPL-2-or-later. */
package org.jlinalg.cli;

import java.util.List;
import java.util.function.DoubleUnaryOperator;

final class LdHeatmapLikelihood {
    private LdHeatmapLikelihood() {}
    record Pair(double ld, int complete) {}
    static Pair estimate(List<byte[]> calls, int a, int b, long[] alt, long[] typed, String measure) {
        // R uses the marginal allele frequencies of each entire locus, even with pairwise missingness.
        boolean majorAltA=alt[a]>typed[a], majorAltB=alt[b]>typed[b];
        double pA=(double)Math.max(alt[a],2*typed[a]-alt[a])/(2*typed[a]);
        double pB=(double)Math.max(alt[b],2*typed[b]-alt[b])/(2*typed[b]);
        long[][] n=new long[3][3];
        int complete=0;
        for (byte[] sample:calls) {
            if (sample[a]<0 || sample[b]<0) continue;
            // Row/column zero represents a homozygote for the major allele.
            n[majorAltA ? 2-sample[a] : sample[a]][majorAltB ? 2-sample[b] : sample[b]]++;
            complete++;
        }
        double minD=Math.max(-pA*pB,-(1-pA)*(1-pB));
        double maxD=Math.min(pA*(1-pB),pB*(1-pA));
        double product=pA*pB;
        double epsilon=Math.ulp(1.0);
        long ab=2*n[0][0]+n[0][1]+n[1][0];
        long aOnly=2*n[0][2]+n[0][1]+n[1][2];
        long bOnly=2*n[2][0]+n[1][0]+n[2][1];
        long neither=2*n[2][2]+n[2][1]+n[1][2];
        DoubleUnaryOperator objective = hap -> {
            double other=1-pA-pB+hap;
            double ll=ab*Math.log(hap) + aOnly*Math.log(pA-hap) + bOnly*Math.log(pB-hap)
                    + neither*Math.log(other) + n[1][1]*Math.log(hap*other + (pA-hap)*(pB-hap));
            return Double.isFinite(ll) ? -ll : Double.MAX_VALUE;
        };
        double d=minimum(objective,product+minD+epsilon,product+maxD-epsilon)-product;
        double r=d/Math.sqrt(pA*pB*(1-pA)*(1-pB));
        return new Pair(measure.equals("r2") ? r*r : Math.abs(d/(d>0 ? maxD : minD)),complete);
    }
    /** R optimize() uses this interior start and absolute tolerance eps^0.25. */
    private static double minimum(DoubleUnaryOperator f, double lower, double upper) {
        double golden=(3-Math.sqrt(5))*0.5, eps=Math.sqrt(Math.ulp(1.0));
        double x=lower+golden*(upper-lower), w=x, v=x;
        double fx=f.applyAsDouble(x), fw=fx, fv=fx, step=0, previous=0;
        for (int iteration=0; iteration<256; iteration++) {
            double mid=(lower+upper)*0.5, tol=eps*Math.abs(x)+Math.sqrt(eps)/3;
            if (Math.abs(x-mid)<=2*tol-(upper-lower)*0.5) return x;
            double numerator=0, denominator=0, old=0;
            if (Math.abs(previous)>tol) {
                double a=(x-w)*(fx-fv), b=(x-v)*(fx-fw);
                numerator=(x-v)*b-(x-w)*a;
                denominator=(b-a)*2;
                if (denominator>0) numerator=-numerator;
                else denominator=-denominator;
                old=previous;
                previous=step;
            }
            if (Math.abs(numerator)>=Math.abs(denominator*0.5*old)
                    || numerator<=denominator*(lower-x) || numerator>=denominator*(upper-x)) {
                previous=x<mid ? upper-x : lower-x;
                step=golden*previous;
            } else {
                step=numerator/denominator;
                double trial=x+step;
                if (trial-lower<2*tol || upper-trial<2*tol) step=x>=mid ? -tol : tol;
            }
            double u=x+(Math.abs(step)>=tol ? step : step>0 ? tol : -tol);
            double fu=f.applyAsDouble(u);
            if (fu<=fx) {
                if (u<x) upper=x; else lower=x;
                v=w; w=x; x=u;
                fv=fw; fw=fx; fx=fu;
            } else {
                if (u<x) lower=u; else upper=u;
                if (fu<=fw || w==x) {
                    v=w; w=u; fv=fw; fw=fu;
                } else if (fu<=fv || v==x || v==w) {
                    v=u; fv=fu;
                }
            }
        }
        throw new ArithmeticException("The bounded genotype-likelihood optimizer did not converge");
    }
}
