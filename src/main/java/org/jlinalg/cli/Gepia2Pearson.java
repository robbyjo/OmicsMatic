/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.math.BigDecimal;
import java.math.MathContext;
import jdistlib.Beta;
import jdistlib.T;

/** Pearson's centered product moment and the exact two-sided null tail in log space. */
final class Gepia2Pearson {
    record Result(double r,double p,double log10P,String status) {
        static Result missing(String why) {return new Result(Double.NaN,Double.NaN,Double.NaN,why);}
    }
    private Gepia2Pearson() {}

    static Result test(double[] x,double[] y) {
        if (x.length!=y.length) throw new IllegalArgumentException("Unequal pair lengths");
        if (x.length<3) return Result.missing("insufficient-pairs");
        double[] a=unit(x),b=unit(y);
        if (a==null) return Result.missing("constant-x");
        if (b==null) return Result.missing("constant-y");
        Sum dot=new Sum();
        for (int i=0;i<a.length;i++) dot.add(a[i]*b[i]);
        double r=Math.max(-1,Math.min(1,dot.value));
        double df=x.length-2.0;
        double logP;
        if (Math.abs(r)<.99) {
            double t=Math.abs(r)*Math.sqrt(df/((1-r)*(1+r)));
            logP=Math.log(2)+T.cumulative(t,df,false,true);
        } else {
            // For two unit vectors, ||a - sign(r)b||²/2 = 1-|r|. Never subtract two near-equal numbers.
            Sum residual=new Sum();
            for (int i=0;i<a.length;i++) {
                double step=a[i]-Math.copySign(1,r)*b[i];
                residual.add(step*step);
            }
            double gap=residual.value/2;
            double logX=gap<1e-14 ? exactLogResidual(x,y) : Math.log(gap*(2-gap));
            if (logX==Double.NEGATIVE_INFINITY)
                return new Result(Math.copySign(1,r),0,Double.NEGATIVE_INFINITY,"ok");
            double z=Math.exp(logX);
            r=Math.copySign(Math.sqrt(Math.max(0,1-z)),r);
            double shape=df/2;
            // I_z(a,1/2)=z^a/(a B(a,1/2))*(1+O(z)); at this cutoff the omitted factor is below double precision.
            logP=logX < -40 ? shape*logX-Math.log(shape)-org.apache.commons.math3.special.Beta.logBeta(shape,.5)
                             : Beta.cumulative(z,shape,.5,true,true);
        }
        logP=Math.min(0,logP);
        return new Result(r,Math.exp(logP),logP/Math.log(10),"ok");
    }

    private static double[] unit(double[] src) {
        double maximum=0;
        for (double x:src) maximum=Math.max(maximum,Math.abs(x));
        int shift=-Math.getExponent(maximum);
        double[] a=new double[src.length];
        double origin=Math.scalb(src[0],shift);
        Sum sum=new Sum();
        for (int i=0;i<a.length;i++) {a[i]=Math.scalb(src[i],shift)-origin;sum.add(a[i]);}
        double mean=sum.value/a.length;
        Sum ss=new Sum();
        for (int i=0;i<a.length;i++) {a[i]-=mean;ss.add(a[i]*a[i]);}
        double norm=Math.sqrt(ss.value);
        if (norm==0) return null;
        for (int i=0;i<a.length;i++) a[i]/=norm;
        return a;
    }

    private static double exactLogResidual(double[] x,double[] y) {
        // Extremely close proportionality: an exact decimal representation of each binary64 input
        // distinguishes a mathematically straight line from a finite P value below normal precision.
        BigDecimal n=BigDecimal.valueOf(x.length),ox=new BigDecimal(x[0]),oy=new BigDecimal(y[0]);
        BigDecimal sx=BigDecimal.ZERO,sy=BigDecimal.ZERO,xx=BigDecimal.ZERO,yy=BigDecimal.ZERO,xy=BigDecimal.ZERO;
        for (int i=0;i<x.length;i++) {
            BigDecimal a=new BigDecimal(x[i]).subtract(ox),b=new BigDecimal(y[i]).subtract(oy);
            sx=sx.add(a);sy=sy.add(b);xx=xx.add(a.multiply(a));yy=yy.add(b.multiply(b));xy=xy.add(a.multiply(b));
        }
        BigDecimal denominator=n.multiply(xx).subtract(sx.multiply(sx)).multiply(n.multiply(yy).subtract(sy.multiply(sy)));
        BigDecimal cross=n.multiply(xy).subtract(sx.multiply(sy));
        BigDecimal det=denominator.subtract(cross.multiply(cross));
        if (det.signum()==0) return Double.NEGATIVE_INFINITY;
        BigDecimal z=det.divide(denominator,MathContext.DECIMAL64);
        int exponent=z.precision()-z.scale()-1;
        return Math.log(z.scaleByPowerOfTen(-exponent).doubleValue())+exponent*Math.log(10);
    }

    private static final class Sum {
        private double value,rounding;
        void add(double x) {
            double corrected=x-rounding;
            double next=value+corrected;
            rounding=(next-value)-corrected;
            value=next;
        }
    }
}
