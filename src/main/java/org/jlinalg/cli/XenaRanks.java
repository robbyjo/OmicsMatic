/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import jdistlib.Normal;
import org.jlinalg.stats.Alternative;
import org.jlinalg.stats.StatisticalTests;

/** Two-sided, unpaired rank-sum tests. Large groups never allocate an exact null distribution. */
final class XenaRanks {
    record Result(double u,double p,String method) {}
    private XenaRanks() {}

    static Result compare(double[] a,double[] b) {
        int m=a.length,n=b.length;
        if (m==0 || n==0) return new Result(Double.NaN,Double.NaN,"insufficient-data");
        double[] x=a.clone(), y=b.clone();
        Arrays.sort(x);
        Arrays.sort(y);
        int i=0,j=0;
        double rankX=0,ties=0;
        while (i<m || j<n) {
            double v=(j==n || i<m && x[i]<=y[j]) ? x[i] : y[j];
            int oldX=i,oldY=j;
            while (i<m && x[i]==v) i++;
            while (j<n && y[j]==v) j++;
            double t=(i-oldX)+(j-oldY);
            rankX+=(i-oldX)*(oldX+(double)oldY+(t+1)/2);
            ties+=t*(t*t-1);
        }
        double u=rankX-m*(m+1.0)/2, count=(double)m*n, size=(double)m+n;
        if (m<50 && n<50 && ties==0) {
            var exact=StatisticalTests.wilcoxonRankSum(a,b,0,Alternative.TWO_SIDED,true);
            return new Result(u,exact.pValue(),"exact");
        }
        double variance=count/12*(size+1-ties/(size*(size-1)));
        if (variance<=0) return new Result(u,Double.NaN,"zero-rank-variance");
        double diff=u-count/2;
        double z=(diff-Math.signum(diff)*.5)/Math.sqrt(variance);
        return new Result(u,2*Normal.cumulative(-Math.abs(z),0,1,true,false),"normal-tie-corrected-continuity");
    }

    static double quantile(double[] sorted,double p) {
        if (sorted.length==0) return Double.NaN;
        double at=(sorted.length-1)*p;
        int lower=(int)at;
        if (lower==sorted.length-1) return sorted[lower];
        double fraction=at-lower;
        return (1-fraction)*sorted[lower]+fraction*sorted[lower+1];
    }
}
