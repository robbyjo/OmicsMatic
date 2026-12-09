/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import jdistlib.T;

/** Row-wise transformations before ranking the genes within each sample. */
final class ViperActivitySignature {
    private ViperActivitySignature() {}

    static double[] ranks(double[] x, boolean rankMissingLast) {
        Integer[] indices = new Integer[x.length];
        int n=0;
        double[] result = new double[x.length];
        Arrays.fill(result, Double.NaN);
        for (int i=0; i<x.length; i++) if (!Double.isNaN(x[i])) indices[n++]=i;
        Arrays.sort(indices, 0, n, Comparator.comparingDouble(i -> x[i]));
        for (int i=0; i<n;) {
            int next=i+1;
            while (next<n && x[indices[next]]==x[indices[i]]) next++;
            double rank=(i+1.0+next)/2;
            for (int j=i; j<next; j++) result[indices[j]]=rank;
            i=next;
        }
        if (rankMissingLast) {
            for (int i=0; i<x.length; i++) if (Double.isNaN(x[i])) result[i]=++n;
        }
        return result;
    }

    private static final class Moments {
        int n;
        double center, m2;
        void add(double x) {
            if (Double.isNaN(x)) return;
            double delta=x-center;
            center+=delta/++n;
            m2+=delta*(x-center);
        }
    }

    record Test(double statistic, double pValue) {}
    static Test contrast(double[] row, int[] groups) {
        var first=new Moments();
        var second=new Moments();
        for (int i=0; i<row.length; i++) {
            if (groups[i]==1) first.add(row[i]);
            if (groups[i]==2) second.add(row[i]);
        }
        if (first.n<2 || second.n<2) return new Test(Double.NaN,Double.NaN);
        int df=first.n+second.n-2;
        double pooled=(first.m2+second.m2)/df;
        double t=(first.center-second.center)/Math.sqrt(pooled*(1.0/first.n+1.0/second.n));
        return new Test(t,Double.isNaN(t) ? Double.NaN : 2*T.cumulative(Math.abs(t),df,false,false));
    }

    static double[][] transform(double[][] expression, String method) {
        if (method.equals("none")) return expression;
        double[][] transformed = new double[expression.length][];
        for (int i=0; i<transformed.length; i++) {
            double[] row=expression[i];
            transformed[i]=switch (method) {
                case "scale" -> scale(row);
                case "mad" -> mad(row);
                case "rank" -> ranks(row,true);
                case "ttest" -> againstRest(row);
                default -> throw new IllegalArgumentException("Unknown signature method: "+method);
            };
        }
        return transformed;
    }

    private static double[] scale(double[] x) {
        var m=new Moments();
        for (double value:x) m.add(value);
        double sd=Math.sqrt(m.m2/Math.max(1,m.n-1));
        return centerScale(x,m.center,sd);
    }

    private static double median(double[] x) {
        double[] copy=x.clone();
        Arrays.sort(copy);
        if (Double.isNaN(copy[copy.length-1])) return Double.NaN;
        return (copy[(copy.length-1)/2]+copy[copy.length/2])/2;
    }

    private static double[] mad(double[] x) {
        double center=median(x);
        double[] deviations=new double[x.length];
        for (int i=0; i<x.length; i++) deviations[i]=Math.abs(x[i]-center);
        return centerScale(x,center,1.4826*median(deviations));
    }

    private static double[] centerScale(double[] x,double center,double scale) {
        double[] y=new double[x.length];
        for (int i=0; i<y.length; i++) y[i]=(x[i]-center)/scale;
        return y;
    }

    private static double[] againstRest(double[] x) {
        var m=new Moments();
        for (double v:x) m.add(v);
        double[] result=new double[x.length];
        int others=m.n-1;
        for (int i=0; i<x.length; i++) {
            if (others<2 || Double.isNaN(x[i])) { result[i]=Double.NaN; continue; }
            // Remove this sample from the row moments to obtain a leave-one-out t statistic.
            double remainingMean=m.center+(m.center-x[i])/others;
            double ss=Math.max(0,m.m2-(x[i]-m.center)*(x[i]-remainingMean));
            result[i]=(x[i]-remainingMean)/Math.sqrt(ss/(others-1)/others);
        }
        return result;
    }
}
