/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.util.*;

/** Sensitivity envelopes for two median-centered triplicates, S0=0. */
final class ReporterBounds {
    private ReporterBounds() {}
    static final int[][] GROUPS = {{0,1,2},{3,4,5}};
    record Range(double lo, double hi) {
        Range {
            if (!Double.isFinite(lo) || !Double.isFinite(hi) || lo > hi)
                throw new IllegalArgumentException("Invalid reporter interval");
        }
        boolean contains(double x) { return lo <= x && x <= hi; }
        Range minus(Range v) { return new Range(Math.nextDown(lo-v.hi), Math.nextUp(hi-v.lo)); }
        double minAbs() { return contains(0) ? 0 : Math.min(Math.abs(lo), Math.abs(hi)); }
        double maxAbs() { return Math.max(Math.abs(lo), Math.abs(hi)); }
    }
    record Band(Range effect, Range se, Range p) {}
    record Decision(Range q, String status) {}

    // Derive the unit from the decimal exponent, including at powers of ten.
    static Range log(String token, int digits) throws IOException {
        try {
            BigDecimal x = new BigDecimal(token).stripTrailingZeros();
            if (digits < 1 || digits > 12 || x.precision() > digits || x.signum() <= 0 ||
                    !Double.isFinite(x.doubleValue()) || x.doubleValue() == 0)
                throw new IOException("Check reporter precision and range for "+token);
            int magnitude = x.precision()-x.scale()-1;
            BigDecimal half = BigDecimal.valueOf(5).scaleByPowerOfTen(magnitude-digits);
            double low = Math.nextDown(x.subtract(half).doubleValue());
            double high = Math.nextUp(x.add(half).doubleValue());
            if (!(low > 0) || !Double.isFinite(high)) throw new IOException("Rescale extreme reporter intensities");
            return new Range(down(Math.log(low)/Math.log(2)), up(Math.log(high)/Math.log(2)));
        } catch (NumberFormatException | ArithmeticException e) {
            throw new IOException("Check the decimal reporter value "+token,e);
        }
    }
    // Small numerical padding independently of the export precision.
    private static double down(double v) { return v-16*Math.ulp(Math.max(1,Math.abs(v))); }
    private static double up(double v) { return v+16*Math.ulp(Math.max(1,Math.abs(v))); }

    static double median(double[] a) {
        Arrays.sort(a);
        return (a[(a.length-1)/2]+a[a.length/2])/2;
    }
    static Range[] medians(Range[][] rows) {
        Range[] result = new Range[6];
        double[] a = new double[rows.length], b = new double[rows.length];
        for (int j=0;j<6;j++) {
            for (int i=0;i<rows.length;i++) {
                a[i]=rows[i][j].lo;
                b[i]=rows[i][j].hi;
            }
            result[j] = new Range(Math.nextDown(median(a)), Math.nextUp(median(b)));
        }
        return result;
    }

    private static Range mean(Range[] row, int[] g) {
        double lo=0, hi=0;
        for (int j:g) {
            lo=Math.nextDown(lo+row[j].lo);
            hi=Math.nextUp(hi+row[j].hi);
        }
        return new Range(Math.nextDown(lo/3), Math.nextUp(hi/3));
    }

    // Two-sided t tail, df=4. Express 1-t/h as 4/h/(h+t) to avoid cancellation.
    private static double tail(double t) {
        double h=Math.hypot(2,t), w=4/h/(h+t);
        return w*w*(1+0.5*(t/h));
    }
    static Band test(Range[] row, int[][] groups) {
        Range effect=mean(row,groups[0]).minus(mean(row,groups[1]));
        // For 3+3 samples, SE^2 is the sum of six within-group pairwise squared gaps / 18.
        double lo=0,hi=0;
        for (int[] g:groups) {
            for (int i=0;i<3;i++) for (int j=0;j<i;j++) {
                Range delta=row[g[i]].minus(row[g[j]]);
                lo+=delta.minAbs()*delta.minAbs();
                hi+=delta.maxAbs()*delta.maxAbs();
            }
        }
        Range se=new Range(Math.max(0,down(Math.sqrt(lo/18))),up(Math.sqrt(hi/18)));
        Range p = se.lo==0 ? new Range(0,1) : new Range(
                Math.max(0,down(tail(effect.maxAbs()/se.lo))),
                Math.min(1,up(tail(effect.minAbs()/se.hi))));
        return new Band(effect,se,p);
    }

    private static int upper(double[] sorted, double v) {
        int a=0,b=sorted.length;
        while (a<b) {
            int mid=(a+b)>>>1;
            if (sorted[mid]<=v) a=mid+1;
            else b=mid;
        }
        return a;
    }
    private static final class Allocation {
        final int[][] groups;
        int count;
        Allocation(int[][] groups) { this.groups=groups; }
    }

    static Decision[] decisions(Range[][] data, int draws, int seed) {
        return decisions(data,PerseusBalanced.sampled(draws,seed));
    }

    static Decision[] decisions(Range[][] data, PerseusBalanced plan) {
        int n=data.length;
        plan.check(n);
        int draws=plan.repetitions();
        // Retain all orders for exhaustive bounds, including possible differences from
        // rounding directed sums. Keep the original seeded mask compression for replay.
        var allocations=new TreeMap<Integer,Allocation>();
        plan.forEach(GROUPS,false,g -> {
            if (plan.exhaustive()) {
                var path=new Allocation(g);
                path.count=1;
                allocations.put(allocations.size(),path);
                return;
            }
            int mask=0;
            for (int j:g[0]) mask|=1<<j;
            allocations.computeIfAbsent(Math.min(mask,63-mask), k->new Allocation(g)).count++;
        });
        double[] low=new double[n], high=new double[n];
        Range[] p=new Range[n];
        for (int i=0;i<n;i++) {
            p[i]=test(data[i],GROUPS).p;
            low[i]=p[i].lo;
            high[i]=p[i].hi;
        }
        Arrays.sort(low);
        Arrays.sort(high);
        long[] minNull=new long[n], maxNull=new long[n];
        double[] a=new double[n], b=new double[n];
        for (var allocation:allocations.values()) {
            for (int i=0;i<n;i++) {
                Range v=test(data[i],allocation.groups).p;
                a[i]=v.lo;
                b[i]=v.hi;
            }
            Arrays.sort(a);
            Arrays.sort(b);
            for (int i=0;i<n;i++) {
                minNull[i]+=(long)allocation.count*upper(b,p[i].lo);
                maxNull[i]+=(long)allocation.count*upper(a,p[i].hi);
            }
        }
        Range[] q=new Range[n];
        double guaranteed=-1, possible=-1;
        for (int i=0;i<n;i++) {
            // The candidate threshold always includes its own observed test.
            int minObserved=upper(high,p[i].lo)+(p[i].lo<p[i].hi?1:0);
            int maxObserved=upper(low,p[i].hi);
            q[i]=new Range(Math.min(1,minNull[i]/((double)draws*maxObserved)),
                           Math.min(1,maxNull[i]/((double)draws*minObserved)));
            if (q[i].hi<=.05) guaranteed=Math.max(guaranteed,p[i].lo);
            if (q[i].lo<=.05) possible=Math.max(possible,p[i].hi);
        }
        Decision[] decisions=new Decision[n];
        for (int i=0;i<n;i++) {
            boolean pass=q[i].hi<=.05 || p[i].hi<=guaranteed;
            decisions[i]=new Decision(q[i], pass ? "STABLE_PASS" :
                    p[i].lo>possible ? "STABLE_FAIL" : "UNRESOLVED");
        }
        return decisions;
    }
}
