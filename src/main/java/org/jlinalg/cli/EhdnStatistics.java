/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.math.BigDecimal;
import java.math.RoundingMode;
import java.util.*;
import org.apache.commons.math3.random.MersenneTwister;
import org.apache.commons.math3.special.Erf;
import org.apache.commons.math3.stat.ranking.NaturalRanking;

/** Calculations and sample ordering used in the v0.9.0 cohort scripts. */
final class EhdnStatistics {
    private final List<String> all,cases,controls;
    private final MersenneTwister random=new MersenneTwister(42);
    EhdnStatistics(Map<String,String> assignments) {
        all=List.copyOf(assignments.keySet());
        cases=all.stream().filter(s->assignments.get(s).equals("case")).toList();
        controls=all.stream().filter(s->assignments.get(s).equals("control")).toList();
    }
    int cases(){return cases.size();}
    int controls(){return controls.size();}
    // NumPy RandomState.choice with replacement uses bounded uint32 rejection sampling.
    int draw(int length) {
        if(length==1) return 0;
        int max=length-1, mask=-1>>>Integer.numberOfLeadingZeros(max),candidate;
        do {candidate=random.nextInt()&mask;} while(candidate>max);
        return candidate;
    }
    double pvalue(Map<String,Double> counts,int permutations) {
        int n=all.size(),nc=cases.size(),i=0;double[] observations=new double[n];
        for(String s:cases) observations[i++]=counts.getOrDefault(s,0.0);
        for(String s:controls) observations[i++]=counts.getOrDefault(s,0.0);
        double[] ranks=new NaturalRanking().rank(observations);
        double observed=0;
        for(i=0;i<nc;i++) observed+=ranks[i];
        if(permutations<0) {
            double mean=nc*(n+1.0)/2,sd=Math.sqrt((double)nc*controls.size()*(n+1.0)/12);
            double z=(observed-mean)/sd;
            double cdf=z<0?0.5*Erf.erfc(-z/Math.sqrt(2)):1-0.5*Erf.erfc(z/Math.sqrt(2));
            return 1-cdf;
        }
        int extreme=0;
        for(i=0;i<permutations;i++) {
            double sum=0;for(int j=0;j<nc;j++) sum+=ranks[draw(n)];
            if(sum>=observed) extreme++;
        }
        return (extreme+1.0)/(permutations+1.0);
    }
    record Outlier(double top,Map<String,Double> high) {}
    Outlier outlier(Map<String,Double> counts) {
        double[] data=new double[all.size()];
        for(int i=0;i<data.length;i++) data[i]=counts.getOrDefault(all.get(i),0.0);
        double[] bootstrap=new double[100],sample=new double[data.length];
        double pos=.95*(data.length-1);int lower=(int)Math.floor(pos),upper=(int)Math.ceil(pos);
        for(int b=0;b<bootstrap.length;b++) {
            for(int j=0;j<sample.length;j++) sample[j]=data[draw(data.length)];
            Arrays.sort(sample);
            double weight=pos-lower;
            bootstrap[b]=sample[lower]*(1-weight)+sample[upper]*weight;
        }
        double mean=meanOfBootstrap(bootstrap);
        for(int i=0;i<bootstrap.length;i++) {
            double delta=bootstrap[i]-mean;bootstrap[i]=delta*delta;
        }
        double sd=Math.max(1,Math.sqrt(meanOfBootstrap(bootstrap))),top=-1;
        Map<String,Double> high=new LinkedHashMap<>();
        for(String s:cases) {
            double value=counts.getOrDefault(s,0.0),z=(value-mean)/sd;
            if(z>1) {high.put(s,value);top=Math.max(top,z);}
        }
        return new Outlier(top,high);
    }
    // The 100 bootstrap values fit in one contiguous NumPy pairwise-reduction block.
    private static double meanOfBootstrap(double[] values) {
        double[] lanes=Arrays.copyOf(values,8);
        int i=8;
        for(;i+8<=values.length;i+=8)
            for(int j=0;j<8;j++) lanes[j]+=values[i+j];
        double sum=((lanes[0]+lanes[1])+(lanes[2]+lanes[3]))+((lanes[4]+lanes[5])+(lanes[6]+lanes[7]));
        for(;i<values.length;i++) sum+=values[i];
        return sum/values.length;
    }
    static String twoDecimals(double d) {
        return new BigDecimal(d).setScale(2,RoundingMode.HALF_EVEN).toPlainString();
    }
}
