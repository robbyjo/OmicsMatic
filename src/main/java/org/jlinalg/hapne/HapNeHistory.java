/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.hapne;

/** HapNe's piecewise demographic history, in generations and reciprocal coalescence rates. */
public final class HapNeHistory {
    static final double MIN_NE = 100, MAX_NE = 1e8;
    final double[] time, ne, rate, accumulated, alpha;
    private final int clipped;

    public HapNeHistory(double[] starts, double[] sizes) {
        if (starts.length == 0 || sizes.length != starts.length || starts[0] != 0)
            throw new IllegalArgumentException("Population history must start at generation 0 with one size per interval.");
        time = starts.clone(); ne = sizes.clone();
        rate = new double[time.length]; accumulated = new double[time.length]; alpha = new double[time.length];
        int clippedCount = 0;
        double weightedChanges = 0;
        for (int i=0;i<time.length;i++) {
            if (!Double.isFinite(time[i]) || i>0 && time[i]<time[i-1] || !Double.isFinite(ne[i]) || ne[i]<=0)
                throw new IllegalArgumentException("History needs nondecreasing finite times and positive finite effective sizes.");
            ne[i] = Math.max(MIN_NE,Math.min(MAX_NE,ne[i]));
            if (ne[i]!=sizes[i]) clippedCount++;
            rate[i]=1/ne[i];
            if (i==0) weightedChanges=ne[0];
            else {
                accumulated[i]=accumulated[i-1]+(time[i]-time[i-1])*rate[i-1];
                weightedChanges+=(ne[i]-ne[i-1])*Math.exp(2*accumulated[i]);
            }
            alpha[i]=Math.exp(2*(time[i]*rate[i]-accumulated[i]))*rate[i]*weightedChanges;
            if (!Double.isFinite(alpha[i]))
                throw new IllegalArgumentException("Overflow in the coalescence/healing model. Inspect very old breakpoints or extreme size changes.");
        }
        clipped=clippedCount;
    }
    public int clipped() { return clipped; }
    public double[] starts() { return time.clone(); }
    public double[] sizes() { return ne.clone(); }

    /** Original exp2pwconst with one-generation discretization and a constant ancestral tail. */
    public static HapNeHistory exponential(double[] knots,double[] sizes) {
        var checked=new HapNeHistory(knots,sizes);
        if (knots.length<2 || knots[knots.length-1]<1 || knots[knots.length-1]>100000)
            throw new IllegalArgumentException("Exponential knots require at least two entries, with a final time from 1 to 100000 generations.");
        double last=knots[knots.length-1]; int n=(int)last;
        double[] t=new double[n], ne=new double[n]; double border=checked.ne[0];
        for (int i=0;i<n;i++) t[i]=n==1?0:i*((last-1)/(n-1));
        for (int k=0;k<knots.length-1;k++) {
            double width=knots[k+1]-knots[k];
            if (!(width>0)) throw new IllegalArgumentException("Exponential knot times must strictly increase.");
            double decay=Math.log(checked.ne[k]/checked.ne[k+1])/width;
            int from=(int)knots[k], to=(int)knots[k+1];
            for (int i=from;i<to;i++) ne[i]=border*Math.exp(-(i-from)*decay);
            border*=Math.exp(-width*decay);
        }
        return new HapNeHistory(t,ne);
    }
}
