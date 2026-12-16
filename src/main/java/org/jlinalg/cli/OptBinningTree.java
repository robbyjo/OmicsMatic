/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;

/** Specialized continuous numerical fit for unweighted x = y and the R046 defaults. */
final class OptBinningTree {
    private OptBinningTree() {}

    static double[] fit(double[] observations, String trajectory, List<String> warnings) {
        double[] x = observations.clone();
        double total = 0;
        for (double v : x) total += v;
        Arrays.sort(x);
        var cuts = new ArrayList<Double>();
        boolean tie = split(x,0,x.length,total,(int)Math.ceil(.05*x.length),cuts);
        if (tie || tiedObjective(x,cuts,total/x.length))
            warnings.add("WARNING. " + trajectory + " has near-tied CART splits or an ambiguous integer objective. "
                    + "Java takes the first maximum and retains all optimal leaves. Use --python for upstream tie choices.");
        return cuts.stream().mapToDouble(v -> v).toArray();
    }

    // Each leaf needs at least ceil(.05*n) observations, hence at most 20
    // leaves are possible. Depth-first and best-first grow the same full tree.
    private static boolean split(double[] x,int lo,int hi,double total,int min,List<Double> cuts) {
        if (hi-lo<2*min || (float)x[hi-1]<=(float)x[lo]+1e-7f) return false;
        double left = 0, best = Double.NEGATIVE_INFINITY, second = best;
        int pos = lo, chosen = -1;
        for (int i=lo+min;i<=hi-min;i++) {
            // scikit-learn compares float32 features while scoring double targets.
            if ((float)x[i]<=(float)x[i-1]+1e-7f) continue;
            if (i-pos<=hi-i) {
                for (int j=pos;j<i;j++) left += x[j];
            } else {
                left = total;
                for (int j=hi-1;j>=i;j--) left -= x[j];
            }
            pos = i;
            double right = total-left;
            double score = left*left/(i-lo) + right*right/(hi-i);
            if (score>best) {
                chosen = i;
                second = best;
                best = score;
            } else second = Math.max(second,score);
        }
        if (chosen<0) return false;
        boolean tie = best-second <= (hi-lo)*Math.ulp(best)*4;
        double a = 0, b = 0;
        for (int i=lo;i<chosen;i++) a += x[i];
        // sklearn partitions the sorted right suffix by successively swapping
        // its first member with its last unplaced member. This rotates it once
        // before summation. Preserve that order even for almost-tied gains.
        for (int i=chosen+1;i<hi;i++) b += x[i];
        b += x[chosen];
        tie |= split(x,lo,chosen,a,min,cuts);
        cuts.add(.5*(float)x[chosen-1] + .5*(float)x[chosen]);
        tie |= split(x,chosen,hi,b,min,cuts);
        return tie;
    }

    // The unconstrained identity-target optimum keeps every leaf. Means are
    // increasing. Any merged mean is a convex combination, so its absolute
    // deviation from the grand mean cannot exceed the largest prior deviation.
    // Check for integer-scaled ties where CP-SAT could also select a merge.
    private static boolean tiedObjective(double[] x,List<Double> cuts,double mean) {
        int n = cuts.size()+1;
        int[] count = new int[n];
        double[] sum = new double[n];
        int k = 0;
        for (double v : x) {
            if (k<cuts.size() && v>=cuts.get(k)) k++;
            count[k]++;
            sum[k] += v;
        }
        for (int start=0;start<n;start++) {
            double total = 0;
            int cells = 0;
            long score = 0;
            for (int j=start;j<n;j++) {
                cells += count[j];
                total += sum[j];
                score += (long)(1e6*Math.abs(sum[j]/count[j]-mean));
                if (j>start && (long)(1e6*Math.abs(total/cells-mean))==score) return true;
            }
        }
        return false;
    }
}
