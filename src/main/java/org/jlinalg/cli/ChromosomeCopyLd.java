/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** Joint chromosome-copy counts and the PopLDdecay/LDBlockShow estimators. */
final class ChromosomeCopyLd {
    int n00, n01, n10, n11;
    double r2, dprime;
    boolean floored;
    boolean compute(PopLdDecayVcf.Site x, PopLdDecayVcf.Site y, boolean joint) {
        int jointlyCalled=0, minorX=0, minorY=0, bothMinor=0;
        for (int w=0;w<x.called().length;w++) {
            long observed=x.called()[w]&y.called()[w], a=x.minor()[w]&observed, b=y.minor()[w]&observed;
            jointlyCalled+=Long.bitCount(observed); minorX+=Long.bitCount(a);
            minorY+=Long.bitCount(b); bothMinor+=Long.bitCount(a&b);
        }
        n11=bothMinor;
        n01=minorY-bothMinor;
        n10=minorX-bothMinor;
        n00=jointlyCalled-minorX-minorY+bothMinor;
        floored=false;
        if (minorX==0 || minorY==0) {
            r2=Double.NaN; dprime=Double.NaN;
            return false;
        }
        double total=jointlyCalled;
        double h00=(jointlyCalled-minorX-minorY+bothMinor)/total;
        double h01=(minorY-bothMinor)/total, h10=(minorX-bothMinor)/total;
        double xMajor=h00+h01, yMajor=h00+h10;
        if (!joint) {
            double b=xMajor*yMajor, a=1.0-(xMajor+yMajor)+b;
            if (a==0 || b==0) {
                floored=true;
                h00=Math.max(h00,1e-10); h01=Math.max(h01,1e-10); h10=Math.max(h10,1e-10);
                xMajor=h00+h01; yMajor=h00+h10;
                b=xMajor*yMajor; a=1.0-(xMajor+yMajor)+b;
            }
            double d=h00-b;
            r2=d*d/(a*b); dprime=0;
        } else {
            double d=h00-xMajor*yMajor;
            double a=d>0 ? (1-xMajor)*yMajor : (1-xMajor)*(1-yMajor);
            double b=d>0 ? xMajor*(1-yMajor) : xMajor*yMajor;
            if (Math.min(a,b)==0) {
                floored=true;
                h00=Math.max(h00,1e-10); h01=Math.max(h01,1e-10); h10=Math.max(h10,1e-10);
                xMajor=h00+h01; yMajor=h00+h10;
                d=h00-xMajor*yMajor;
                a=d>0 ? (1-xMajor)*yMajor : (1-xMajor)*(1-yMajor);
                b=d>0 ? xMajor*(1-yMajor) : xMajor*yMajor;
            }
            double absoluteD=Math.abs(d);
            dprime=absoluteD/Math.min(a,b);
            r2=(absoluteD/a)*(absoluteD/b);
        }
        return true;
    }

}
