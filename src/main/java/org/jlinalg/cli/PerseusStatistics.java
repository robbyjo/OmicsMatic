/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import jdistlib.F;
import jdistlib.T;

/** Statistics on complete numerical groups. See docs/literature/perseus.md. */
final class PerseusStatistics {
    private PerseusStatistics() {}

    // Subtractive generator compatible with seeded .NET System.Random.
    // Zero-based circular buffer. The polar transform returns y first.
    static final class Draws {
        private final int[] state = new int[55];
        private int offset;
        private double spare = Double.NaN;
        Draws(long seed) {
            if (seed<Integer.MIN_VALUE || seed>Integer.MAX_VALUE)
                throw new IllegalArgumentException("Use a signed 32-bit seed");
            int last=161803398-(int)Math.min(Integer.MAX_VALUE,Math.abs(seed));
            state[54]=last;
            int next=1;
            for (int i=1;i<55;i++) {
                state[(21*i)%55-1]=next;
                int d=last-next;
                last=next;
                next=d<0 ? d+Integer.MAX_VALUE : d;
            }
            for (int turn=0;turn<220;turn++) {
                int i=turn%55;
                state[i]-=state[(i+31)%55];
                if (state[i]<0) state[i]+=Integer.MAX_VALUE;
            }
        }
        double uniform() {
            int v=state[offset]-state[(offset+21)%55];
            if (v==Integer.MAX_VALUE) v--;
            if (v<0) v+=Integer.MAX_VALUE;
            state[offset]=v;
            offset=(offset+1)%55;
            return v*(1.0/Integer.MAX_VALUE);
        }
        double nextGaussian() {
            if (!Double.isNaN(spare)) {
                double v=spare;
                spare=Double.NaN;
                return v;
            }
            double x,y,r;
            do {
                x=uniform()*2-1;
                y=uniform()*2-1;
                r=x*x+y*y;
            } while (r>=1 || r==0);
            double scale=Math.sqrt(-2*Math.log(r)/r);
            spare=x*scale;
            return y*scale;
        }
        private void shuffle(int[] a) {
            for (int i=0;i+1<a.length;i++) {
                int j=i+(int)(uniform()*(a.length-i));
                int v=a[i]; a[i]=a[j]; a[j]=v;
            }
        }
        int[][] balance(int[][] groups) {
            int n=groups.length;
            int[] order=new int[n];
            int[][] shuffled=new int[n][];
            for (int i=0;i<n;i++) {
                order[i]=i;
                shuffled[i]=groups[i].clone();
                shuffle(shuffled[i]);
            }
            shuffle(order);
            return PerseusBalanced.deal(groups,order,shuffled);
        }
    }

    record Test(double difference,double se,double df,double statistic,double p,double adjusted,double adjustedP) {
        Test {
            if (!Double.isFinite(statistic) || !Double.isFinite(adjusted) || !Double.isFinite(p)
                    || !Double.isFinite(adjustedP) || !Double.isFinite(df))
                throw new IllegalArgumentException("Nonfinite statistic. Check the measurement scale.");
        }
    }
    private static double mean(double[] row,int[] group) {
        double sum=0;
        for (int i:group) sum+=row[i];
        return sum/group.length;
    }
    private static double ss(double[] row,int[] group,double mean) {
        double sum=0;
        for (int i:group) {
            double d=row[i]-mean;
            sum+=d*d;
        }
        if (!Double.isFinite(sum)) throw new IllegalArgumentException("Rescale nonfinite group sums of squares");
        return sum;
    }
    static Test two(double[] row,int[] a,int[] b,boolean welch,double s0) {
        return two(row,a,b,welch,s0,mean(row,a),mean(row,b));
    }

    // Repeated log intensities can acquire a spurious variance when sum / n rounds away from the input.
    private static double ibaqMean(double[] row,int[] group) {
        double first = row[group[0]];
        for (int i : group) if (row[i] != first) return mean(row,group);
        return first;
    }

    static Test ibaqTwo(double[] row,int[] a,int[] b,boolean welch) {
        return two(row,a,b,welch,0,ibaqMean(row,a),ibaqMean(row,b));
    }

    private static Test two(double[] row,int[] a,int[] b,boolean welch,double s0,double x,double y) {
        double diff=x-y;
        double vx=ss(row,a,x), vy=ss(row,b,y);
        int n=a.length,m=b.length;
        double df=n+m-2, var=(vx+vy)/df*(1.0/n+1.0/m);
        if (welch && (vx>0 || vy>0)) {
            double u=vx/(n-1)/n, v=vy/(m-1)/m;
            var=u+v;
            double r=u/var, s=v/var;
            df=1/(r*r/(n-1)+s*s/(m-1));
        }
        if (!Double.isFinite(var)) throw new IllegalArgumentException("Rescale group variance");
        if (var==0) return new Test(diff,0,df,0,1,0,1);
        double se=Math.sqrt(var), t=diff/se, adjusted=diff/(se+s0);
        double p=2*T.cumulative(-Math.abs(t),df,true,false);
        return new Test(diff,se,df,t,p,adjusted,s0==0?p:2*T.cumulative(-Math.abs(adjusted),df,true,false));
    }
    static Test anova(double[] row,int[][] groups,double s0) {
        int n=row.length,k=groups.length;
        double overall=0, between=0, within=0, logSize=0;
        for (double v:row) overall+=v;
        overall/=n;
        for (int[] group:groups) {
            double m=mean(row,group), d=m-overall;
            between+=group.length*d*d;
            within+=ss(row,group,m);
            logSize+=Math.log(group.length);
        }
        double a=k-1,b=n-k;
        if (within==0) return new Test(Double.NaN,0,b,0,1,0,1);
        double f=between*b/a/within;
        double factor=n/Math.exp(2*logSize/k);
        double denom=Math.sqrt(factor*a*within/b);
        double adj=s0==0?f:(factor*between/(denom+s0))/(denom+s0);
        double p=F.cumulative(f,a,b,false,false);
        return new Test(Double.NaN,denom,b,f,p,adj,s0==0?p:F.cumulative(adj,a,b,false,false));
    }

    record Threshold(double p, int observed, long nullCount, double q, boolean selected) {}
    record Report(Test[] tests,double[] q,boolean[] selected,Threshold[] thresholds) {}
    static Report permutation(double[][] rows,int[][] groups,boolean anova,double s0,int draws,int seed) {
        return permutation(rows,groups,anova,s0,PerseusBalanced.sampled(draws,seed));
    }
    static Report permutation(double[][] rows,int[][] groups,boolean anova,double s0,PerseusBalanced plan) {
        plan.check(rows.length);
        int draws=plan.repetitions();
        int size=rows.length;
        Test[] tests=new Test[size];
        double[] p=new double[size];
        for (int i=0;i<size;i++) {
            tests[i]=anova ? anova(rows[i],groups,s0) : two(rows[i],groups[0],groups[1],false,s0);
            p[i]=tests[i].adjustedP();
        }
        Arrays.sort(p);
        // Count null values at their first qualifying observed threshold, then prefix-sum.
        // This avoids storing draws * size values. Equal tails enter together.
        long[] start=new long[size+1];
        if (size>0) plan.forEach(groups,anova,shuffled -> {
            for (double[] row:rows) {
                Test v=anova ? anova(row,shuffled,s0) : two(row,shuffled[0],shuffled[1],false,s0);
                start[lower(p,v.adjustedP())]++;
            }
        });
        double threshold=-1;
        double[] estimates=new double[size], q=new double[size];
        boolean[] selected=new boolean[size];
        long nullCount=0;
        for (int i=0;i<size;) {
            nullCount+=start[i];
            int end=i+1;
            while (end<size && p[end]==p[i]) end++;
            estimates[i]=Math.min(1.0,nullCount/((double)draws*end));
            start[i]=nullCount;
            if (estimates[i]<=0.05) threshold=p[i];
            i=end;
        }
        for (int i=0;i<size;i++) {
            double value=tests[i].adjustedP();
            q[i]=estimates[lower(p,value)];
            selected[i]=value<=threshold;
        }
        var table=new java.util.ArrayList<Threshold>();
        if (plan.exhaustive()) {
            for (int i=0;i<size;) {
                int end=i+1;
                while (end<size && p[end]==p[i]) end++;
                table.add(new Threshold(p[i],end,start[i],estimates[i],p[i]<=threshold));
                i=end;
            }
        }
        return new Report(tests,q,selected,table.toArray(Threshold[]::new));
    }
    private static int lower(double[] sorted,double value) {
        int lo=0,hi=sorted.length;
        while (lo<hi) {
            int mid=(lo+hi)>>>1;
            if (sorted[mid]<value) lo=mid+1;
            else hi=mid;
        }
        return lo;
    }
}
