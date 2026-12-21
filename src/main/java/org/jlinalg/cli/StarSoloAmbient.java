/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

/** Simple Good-Turing profile and STARsolo's multinomial lower-tail test. */
final class StarSoloAmbient {
    private StarSoloAmbient() {}

    static double[] estimate(int[] counts,boolean[] detected,List<String> warnings) throws IOException {
        var histogram=new TreeMap<Integer,Integer>();
        long total=0;
        int unseen=0;
        for (int g=0;g<counts.length;g++) if (detected[g]) {
            if (counts[g]==0) unseen++;
            else histogram.merge(counts[g],1,Integer::sum);
            total+=counts[g];
        }
        int n=histogram.size();
        if (n<5) throw new IOException("Good-Turing requires at least five distinct positive ambient counts. "
                +"Review the raw matrix and ambient rank range");
        if (total>0xffffffffL) throw new IOException("Ambient counts exceed STARsolo's 32-bit total");
        double reserved=histogram.getOrDefault(1,0)/(double)total;
        if (unseen>0 && reserved==0) warnings.add("No ambient singletons. As in STARsolo, genes absent from "
                +"ambient counts have zero log weight and are excluded from sampling. Review the ambient range.");
        int[] r=histogram.keySet().stream().mapToInt(Integer::intValue).toArray();
        double[] x=new double[n], y=new double[n];
        double mx=0,my=0;
        for (int i=0;i<n;i++) {
            int left=i==0 ? 0 : r[i-1];
            double right=i==n-1 ? 2.0*r[i]-left : r[i+1];
            x[i]=Math.log(r[i]);
            y[i]=Math.log(2.0*histogram.get(r[i])/(right-left));
            mx+=x[i]; my+=y[i];
        }
        mx/=n; my/=n;
        double cross=0,ss=0;
        for (int i=0;i<n;i++) {
            cross+=(x[i]-mx)*(y[i]-my);
            ss+=(x[i]-mx)*(x[i]-mx);
        }
        double slope=cross/ss, intercept=my-slope*mx;
        boolean smooth=false;
        var adjusted=new HashMap<Integer,Double>();
        double mass=0;
        for (int frequency:r) {
            double f=histogram.get(frequency), next=histogram.getOrDefault(frequency+1,0);
            double k=frequency+1.0;
            double model=k*Math.exp(intercept+slope*Math.log(k))/Math.exp(intercept+slope*Math.log(frequency));
            double empirical=k*next/f;
            double se=Math.sqrt(k*k*next/(f*f)*(1+next/f));
            if (next==0 || Math.abs(empirical-model)<=1.96*se) smooth=true;
            double value=smooth ? model : empirical;
            adjusted.put(frequency,value);
            mass+=f*value;
        }
        double[] profile=new double[counts.length];
        double sum=0;
        for (int g=0;g<counts.length;g++) if (detected[g]) {
            profile[g]=counts[g]==0 ? reserved/unseen : (1-reserved)*adjusted.get(counts[g])/mass;
            sum+=profile[g];
        }
        if (!(sum>0 && Double.isFinite(sum))) throw new IOException("Undefined Good-Turing profile");
        for (int g=0;g<profile.length;g++) profile[g]/=sum;
        return profile;
    }

    // Unsigned 32-bit MT19937 initialization and libstdc++'s low-word-first
    // generate_canonical<double,53>. A Java Random.nextDouble() changes the tail ranks.
    static final class Draws {
        private final int[] mt=new int[624];
        private int next;
        void seed(int s) {
            mt[0]=s;
            for (int i=1;i<624;i++) mt[i]=1812433253*(mt[i-1]^(mt[i-1]>>>30))+i;
            next=624;
        }
        private long word() {
            if (next==624) {
                for (int i=0;i<624;i++) {
                    int y=(mt[i]&0x80000000)|(mt[(i+1)%624]&0x7fffffff);
                    mt[i]=mt[(i+397)%624]^(y>>>1)^((y&1)==0 ? 0 : 0x9908b0df);
                }
                next=0;
            }
            int y=mt[next++];
            y^=y>>>11;
            y^=(y<<7)&0x9d2c5680;
            y^=(y<<15)&0xefc60000;
            return Integer.toUnsignedLong(y^(y>>>18));
        }
        double uniform() {
            double u=(word()+word()*0x1.0p32)*0x1.0p-64;
            return Math.min(u,Math.nextDown(1.0));
        }
    }

    static final class Test {
        final int column, size;
        int lower;
        double observed,p,adjusted;
        Test(int column,int size) { this.column=column; this.size=size; }
    }

    static void evaluate(StarSoloCountMatrix m,double[] profile,Test[] tests,int simulations) throws IOException {
        if (tests.length==0) return;
        int max=tests[0].size;
        if (max==Integer.MAX_VALUE || 24L*(max+1L)>Runtime.getRuntime().maxMemory()/3)
            throw new IOException("Candidate UMI depth exceeds the simulation memory budget. Check counts or increase heap");
        double[] log=new double[max+1],factorial=new double[max+1],logP=new double[profile.length];
        for (int i=1;i<=max;i++) {
            log[i]=Math.log(i);
            factorial[i]=factorial[i-1]+log[i];
        }
        int n=0;
        double sum=0;
        for (int g=0;g<profile.length;g++) if (profile[g]>0) {
            logP[g]=Math.log(profile[g]); n++; sum+=profile[g];
        }
        for (Test t:tests) {
            double denom=0,weighted=0;
            for (int i=m.pointer[t.column];i<m.pointer[t.column+1];i++) {
                denom+=factorial[m.count(i)];
                weighted+=logP[m.gene(i)]*m.count(i);
            }
            t.observed=factorial[t.size]-denom+weighted;
        }
        double[] cdf=new double[n],weights=new double[n];
        double cumulative=0;
        for (int g=0,j=0;g<profile.length;g++) if (profile[g]>0) {
            cumulative+=profile[g]/sum;
            cdf[j]=cumulative; weights[j++]=logP[g];
        }
        cdf[n-1]=1;
        var rng=new Draws();
        int[] sampled=new int[n],touched=new int[Math.min(n,max)];
        // Stream a replicate at a time. Each prefix is shared by all cells of the same depth.
        for (int rep=0;rep<simulations;rep++) {
            if (Thread.currentThread().isInterrupted()) throw new IOException("Cell filtering interrupted");
            rng.seed(19760110*(rep+1));
            int distinct=0,candidate=tests.length-1;
            double likelihood=0;
            for (int depth=1;depth<=max;depth++) {
                double u=rng.uniform();
                int lo=0,hi=n-1;
                while (lo<hi) {
                    int mid=(lo+hi)>>>1;
                    if (cdf[mid]<u) lo=mid+1;
                    else hi=mid;
                }
                if (sampled[lo]==0) touched[distinct++]=lo;
                likelihood=likelihood+weights[lo]+log[depth]-log[++sampled[lo]];
                while (candidate>=0 && tests[candidate].size==depth) {
                    Test t=tests[candidate--];
                    if (likelihood<t.observed) t.lower++;
                }
            }
            for (int i=0;i<distinct;i++) sampled[touched[i]]=0;
        }
        Test[] ranked=tests.clone();
        Arrays.sort(ranked,Comparator.comparingInt(t->t.lower));
        double previous=1;
        for (int i=ranked.length-1;i>=0;i--) {
            Test t=ranked[i];
            t.p=(1.0+t.lower)/(1.0+simulations);
            previous=Math.min(previous,t.p*ranked.length/(i+1));
            t.adjusted=previous;
        }
    }
}
