/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.function.DoubleUnaryOperator;

/** Golden-section bracketing and Brent interpolation with ANGSD's kmath starting points and tolerances. */
final class AngsdXBrent {
    private static final double EXPAND=1.6180339887, GOLDEN=0.3819660113, TINY=1e-20;
    private AngsdXBrent() {}

    static double minimum(DoubleUnaryOperator f,double second,double tolerance) {
        double a=1e-6, b=second, fa=f.applyAsDouble(a), fb=f.applyAsDouble(b);
        if (fb>fa) {
            double value=a;a=b;b=value;
            value=fa;fa=fb;fb=value;
        }
        double c=b+EXPAND*(b-a), fc=f.applyAsDouble(c);
        for (int step=0;fb>fc;step++) {
            if (step==100 || !Double.isFinite(c)) throw new ArithmeticException("ANGSD could not bracket the likelihood minimum");
            double limit=b+100*(c-b);
            double r=(b-a)*(fb-fc), q=(b-c)*(fb-fa);
            double difference=q-r;
            if (Math.abs(difference)<TINY) difference=q>r ? TINY : -TINY;
            double u=b-((b-c)*q-(b-a)*r)/(2*difference);
            double fu;
            if (between(u,b,c)) {
                fu=f.applyAsDouble(u);
                if (fu<fc) {a=b;b=u;fb=fu;break;}
                if (fu>fb) {c=u;break;}
                u=c+EXPAND*(c-b);fu=f.applyAsDouble(u);
            } else if (between(u,c,limit)) {
                fu=f.applyAsDouble(u);
                if (fu<fc) {
                    b=c;c=u;u=c+EXPAND*(c-b);
                    fb=fc;fc=fu;fu=f.applyAsDouble(u);
                } else {a=b;b=c;c=u;fb=fc;break;}
            } else {
                u=between(limit,c,u) ? limit : c+EXPAND*(c-b);
                fu=f.applyAsDouble(u);
            }
            a=b;b=c;c=u;fa=fb;fb=fc;fc=fu;
        }
        return bracketed(f,a,b,c,fb,tolerance,TINY,GOLDEN,100);
    }

    // Shared Brent iteration. Callers choose their original absolute tolerance, golden step
    // and iteration cap; some historical optimizers deliberately started outside the bracket.
    static double bracketed(DoubleUnaryOperator f,double a,double b,double c,double fb,
                            double tolerance,double absolute,double golden,int maxIterations) {
        double left=Math.min(a,c), right=Math.max(a,c);
        double w=b,v=b,fw=fb,fv=fb,previousSpan=0,delta=0;
        for (int iteration=0;iteration<maxIterations;iteration++) {
            double mid=(left+right)/2, tol=tolerance*Math.abs(b)+absolute;
            if (Math.abs(b-mid)<=2*tol-(right-left)/2) break;
            boolean interpolate=false;
            if (Math.abs(previousSpan)>tol) {
                double r=(b-w)*(fb-fv), q=(b-v)*(fb-fw);
                double numerator=(b-v)*q-(b-w)*r, denominator=2*(q-r);
                if (denominator>0) numerator=-numerator;
                else denominator=-denominator;
                double old=previousSpan;
                previousSpan=delta;
                // Preserve the source comparison order when a trial likelihood is NaN.
                interpolate=!(Math.abs(numerator)>=Math.abs(0.5*denominator*old)
                        || numerator<=denominator*(left-b) || numerator>=denominator*(right-b));
                if (interpolate) {
                    delta=numerator/denominator;
                    double trial=b+delta;
                    if (trial-left<2*tol || right-trial<2*tol) delta=mid>b ? tol : -tol;
                }
            }
            if (!interpolate) {
                previousSpan=b>=mid ? left-b : right-b;
                delta=golden*previousSpan;
            }
            double u=b+(Math.abs(delta)>=tol ? delta : (delta>0 ? tol : -tol)), fu=f.applyAsDouble(u);
            if (fu<=fb) {
                if (u>=b) left=b; else right=b;
                v=w;w=b;b=u;fv=fw;fw=fb;fb=fu;
            } else {
                if (u<b) left=u; else right=u;
                if (fu<=fw || w==b) {v=w;w=u;fv=fw;fw=fu;}
                else if (fu<=fv || v==b || v==w) {v=u;fv=fu;}
            }
        }
        return b;
    }

    private static boolean between(double point,double a,double b) {
        return (a<point && point<b) || (b<point && point<a);
    }
}
