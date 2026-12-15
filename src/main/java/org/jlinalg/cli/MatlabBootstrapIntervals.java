/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import jdistlib.Normal;

final class MatlabBootstrapIntervals {
    private MatlabBootstrapIntervals() {}

    record Interval(double lower, double upper, double bias, double acceleration) {}

    static double percentile(double[] sorted, double probability) {
        double index = Math.max(0, Math.min(sorted.length - 1, sorted.length * probability - 0.5));
        int lo = (int) Math.floor(index);
        double fraction = index-lo;
        if (fraction == 0) return sorted[lo];
        return (1-fraction)*sorted[lo] + fraction*sorted[lo+1];
    }

    static Interval interval(double[] x, double estimate, double[] replicates, double alpha, String type) {
        double tail = alpha/2;
        double upperZ = Normal.quantile(tail,0,1,false,false);
        if (type.equals("norm")) {
            double mean = Arrays.stream(replicates).average().orElseThrow();
            double sumSquares = 0;
            for (double b : replicates) sumSquares += (b-mean)*(b-mean);
            double margin = upperZ*Math.sqrt(sumSquares/(replicates.length-1));
            double center = estimate+(estimate-mean);
            return new Interval(center-margin,center+margin,Double.NaN,Double.NaN);
        }
        double[] sorted = replicates.clone();
        Arrays.sort(sorted);
        if (type.equals("per"))
            return new Interval(percentile(sorted,tail),percentile(sorted,1-tail),Double.NaN,Double.NaN);
        int below = 0, equal = 0;
        for (double b : sorted) {
            if (b < estimate) below++;
            if (b == estimate) equal++;
        }
        double bias = Normal.quantile((below+0.5*equal)/sorted.length,0,1,true,false);
        double acc = 0;
        if (type.equals("bca")) {
            // For the mean, centered jackknife influence values are proportional to x - mean(x).
            double scale = 0;
            for (double v : x) scale = Math.max(scale,Math.abs(v-estimate));
            if (scale == 0) return new Interval(Double.NaN,Double.NaN,bias,Double.NaN);
            double squares=0, cubes=0;
            for (double v : x) {
                double d=(v-estimate)/scale;
                squares+=d*d;
                cubes+=d*d*d;
            }
            acc=cubes/(6*squares*Math.sqrt(squares));
        }
        if (!Double.isFinite(bias)) return new Interval(Double.NaN,Double.NaN,bias,acc);
        double lo = adjusted(-upperZ,bias,acc), hi = adjusted(upperZ,bias,acc);
        if (!Double.isFinite(lo) || !Double.isFinite(hi) || lo>hi)
            return new Interval(Double.NaN,Double.NaN,bias,acc);
        return new Interval(percentile(sorted,lo),percentile(sorted,hi),bias,acc);
    }

    private static double adjusted(double z,double bias,double acceleration) {
        double shifted=z+bias;
        double denominator=1-acceleration*shifted;
        if (denominator<=0) return Double.NaN;
        return Normal.cumulative(bias+shifted/denominator,0,1,true,false);
    }
}
