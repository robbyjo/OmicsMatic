/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.apache.commons.math3.stat.descriptive.moment.StandardDeviation;

/** ggdist 3.3.3's default unweighted, trimmed Gaussian eye on numeric samples. */
final class GgdistEye {
    private static final int POINTS = 501;
    private static final int BINS = 1000;
    private GgdistEye() {}
    record Estimate(List<GgdistStats.Slab> slab,double bandwidth,boolean fallback) {}

    private static double quantile(double[] sorted,double p) {
        double h = (sorted.length - 1) * p;
        int i = (int) h;
        if (i == sorted.length - 1 || h == i) return sorted[i];
        double f = h - i;
        return (1 - f) * sorted[i] + f * sorted[i + 1];
    }
    private static double[] pairCounts(double[] v,double delta) {
        // R bw.SJ bins trunc(x/delta), preserving its anchoring at zero.
        // Using multiplicities counts the same unordered pairs in O(n + BINS²).
        double lowBin = truncate(v[0]/delta);
        boolean subtract = v.length <= 500 && (lowBin < Integer.MIN_VALUE || v[v.length - 1]/delta > Integer.MAX_VALUE);
        int[] bins = new int[BINS + 1];
        for (double x : v) {
            int bin = subtract ? (int)((x-v[0])/delta) : (int)(truncate(x/delta)-lowBin);
            if (bin < 0 || bin > BINS) throw new IllegalArgumentException("Numerical range exceeds the bandwidth bin grid");
            bins[bin]++;
        }
        double[] counts = new double[BINS];
        for (int i = 0; i < bins.length; i++) {
            double n = bins[i];
            if (n == 0) continue;
            counts[0] += n * (n - 1) / 2;
            for (int j = 0; j < i; j++) counts[Math.min(i-j,BINS-1)] += n * bins[j];
        }
        return counts;
    }
    private static double truncate(double x) { return x < 0 ? Math.ceil(x) : Math.floor(x); }
    private static double derivative(double[] counts,double delta,int n,double h,boolean sixth) {
        double sum = 0;
        for (int i = 0; i < counts.length; i++) {
            double z = i * delta / h;
            double s = z*z;
            if (s >= 1000) break;
            double factor = sixth ? ((s-15)*s+45)*s-15 : (s-6)*s+3;
            sum += Math.exp(-0.5*s) * factor * counts[i];
        }
        double diagonal = sixth ? -15.0*n : 3.0*n;
        return (2*sum+diagonal) / ((double)n*(n-1)*Math.pow(h,sixth ? 7 : 5)*Math.sqrt(2*Math.PI));
    }
    private static double dpi(double[] v,double sd,double iqr) {
        double n = v.length;
        double delta = (v[v.length-1]-v[0])*1.01/BINS;
        double h = 1.23*Math.min(sd,iqr/1.349)*Math.pow(n,-1.0/9);
        if (!(delta > 0 && h > 0)) return Double.NaN;
        double[] counts = pairCounts(v,delta);
        double td = -derivative(counts,delta,v.length,h,true);
        if (!(td > 0)) return Double.NaN;
        double h4 = Math.pow(2.394/(n*td),1.0/7);
        double sd4 = derivative(counts,delta,v.length,h4,false);
        return Math.pow(1/(2*Math.sqrt(Math.PI)*n*sd4),.2);
    }
    static Estimate estimate(double[] values) {
        if (values.length == 0) throw new IllegalArgumentException("Empty density sample");
        double[] v = values.clone();
        Arrays.sort(v);
        int n = v.length;
        double min = v[0], max = v[n-1];
        if (!Double.isFinite(min) || !Double.isFinite(max)) throw new IllegalArgumentException("Expected finite density values");
        if (min == max) return new Estimate(List.of(new GgdistStats.Slab(min,0,0),
                new GgdistStats.Slab(min,Double.POSITIVE_INFINITY,1),new GgdistStats.Slab(min,0,1)),Double.NaN,false);
        double sd = new StandardDeviation().evaluate(v);
        double iqr = quantile(v,.75)-quantile(v,.25);
        double bw = dpi(v,sd,iqr);
        boolean fallback = !(bw > 0 && Double.isFinite(bw));
        if (fallback) {
            double spread = Math.min(sd,iqr/1.34);
            bw = .9*(spread > 0 ? spread : sd)*Math.pow(n,-.2);
        }
        double tail = Math.pow(.01,1.0/n);
        double boundLo = 2*min-quantile(v,1-tail), boundHi = 2*max-quantile(v,tail);
        boolean left = min-3*bw <= boundLo, right = boundHi <= max+3*bw;
        double lo = left ? boundLo : min-3*bw, hi = right ? boundHi : max+3*bw;
        double width = hi-lo;
        int grids = 1 + (left ? 1 : 0) + (right ? 1 : 0);
        var raw = Ggplot2Density.withBandwidth(v,left ? lo-width : lo,right ? hi+width : hi,bw,1+(POINTS-1)*grids,false);
        int start = left ? POINTS-1 : 0;
        double[] x = Arrays.copyOfRange(raw.x(),start,start+POINTS);
        double[] f = Arrays.copyOfRange(raw.density(),start,start+POINTS);
        for (int i=0;i<POINTS;i++) {
            if (left) f[i] += raw.density()[POINTS-1-i];
            if (right) f[i] += raw.density()[raw.density().length-1-i];
        }
        var folded = new Ggplot2Density.Grid(x,f,bw);
        var slab = new ArrayList<GgdistStats.Slab>(POINTS);
        boolean trim = lo < min || hi > max;
        int seen = 0;
        for (int i=0;i<POINTS;i++) {
            double at = trim ? (i == POINTS-1 ? max : min+i*((max-min)/(POINTS-1))) : x[i];
            while (seen < n && v[seen] <= at) seen++;
            double pdf = trim ? Ggplot2Density.interpolate(folded,at) : f[i];
            slab.add(new GgdistStats.Slab(at,pdf,(double)seen/n));
        }
        return new Estimate(List.copyOf(slab),bw,fallback);
    }
}
