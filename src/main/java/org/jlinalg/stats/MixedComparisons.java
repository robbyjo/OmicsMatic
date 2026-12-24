/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.util.*;
import jdistlib.T;

/** Pairwise estimates with contrast-specific denominator degrees of freedom. */
public final class MixedComparisons {
    private MixedComparisons() {}
    public record Difference(double estimate, double se, double df) {
        public Difference {
            if (!Double.isFinite(estimate) || !(se>0 && Double.isFinite(se)) || !(df>0 && Double.isFinite(df)))
                throw new IllegalArgumentException("Require finite estimates, positive SE and positive df");
        }
        public double t() { return estimate/se; }
        public double p() { return 2*T.cumulative(Math.abs(t()),df,false,false); }
    }
    public record Result(double adjusted, double lower, double upper) {}

    /** Welch inference for two independent groups at a single visit. */
    public static Difference welch(int n1,double mean1,double variance1,int n2,double mean2,double variance2) {
        if (n1<2 || n2<2 || !(variance1>=0 && variance2>=0))
            throw new IllegalArgumentException("Need two or more observed subjects per group for visit-wise Welch comparisons");
        double a=variance1/n1, b=variance2/n2, s=a+b;
        double df=1/((a/s)*(a/s)/(n1-1)+(b/s)*(b/s)/(n2-1));
        return new Difference(mean1-mean2,Math.sqrt(s),df);
    }

    /** One explicit family. Holm variants use pointwise confidence intervals. */
    public static List<Result> adjust(List<Difference> data, int levels, String method, double alpha) {
        if (!(alpha>0 && alpha<1) || data.isEmpty())
            throw new IllegalArgumentException("Use a nonempty comparison family and 0 < alpha < 1");
        int m=data.size();
        boolean tukey=method.equals("tukey");
        if (tukey && (levels<2 || (long)levels*(levels-1)/2!=m))
            throw new IllegalArgumentException("Tukey requires every pair of one set of means");
        if (!Set.of("none","holm","holm-sidak","tukey","bonferroni","sidak").contains(method))
            throw new IllegalArgumentException("Unknown adjustment method");
        double[] p=new double[m], adjusted=new double[m];
        Integer[] order=new Integer[m];
        for (int i=0;i<m;i++) {
            order[i]=i;
            p[i]=data.get(i).p();
            if (!(p[i]>=0 && p[i]<=1)) throw new IllegalArgumentException("Unresolved Student t probability");
        }
        Arrays.sort(order,Comparator.comparingDouble(i->p[i]));
        double last=0;
        for (int rank=0;rank<m;rank++) {
            int i=order[rank], remaining=m-rank;
            adjusted[i]=switch (method) {
                case "holm" -> Math.max(last,Math.min(1,p[i]*remaining));
                case "holm-sidak" -> Math.max(last,sidak(p[i],remaining));
                case "bonferroni" -> Math.min(1,p[i]*m);
                case "sidak" -> sidak(p[i],m);
                default -> p[i];
            };
            last=adjusted[i];
        }
        double tail=switch (method) {
            case "sidak" -> -Math.expm1(Math.log1p(-alpha)/m);
            case "bonferroni" -> alpha/m;
            default -> alpha;
        };
        List<Result> results=new ArrayList<>(m);
        Map<Double,Double> critical=new HashMap<>();
        for (int i=0;i<m;i++) {
            Difference d=data.get(i);
            double cutoff;
            if (tukey && levels>2) {
                if (d.df<2 || 1-alpha==1)
                    throw new IllegalArgumentException("Tukey requires at least two denominator df and a representable confidence level");
                var range=new StudentizedRangeTail(levels,d.df);
                adjusted[i]=range.probability(Math.abs(d.t())*Math.sqrt(2));
                cutoff=critical.computeIfAbsent(d.df,key->range.critical(1-alpha)/Math.sqrt(2));
            } else cutoff=T.quantile(tail/2,d.df,false,false);
            double margin=d.se*cutoff;
            if (!(adjusted[i]>=0 && adjusted[i]<=1 && margin>0 && Double.isFinite(margin+Math.abs(d.estimate))
                    && Double.isFinite(d.t())))
                throw new IllegalArgumentException("Nonfinite contrast. Check scale, df and confidence level");
            results.add(new Result(adjusted[i],d.estimate-margin,d.estimate+margin));
        }
        return List.copyOf(results);
    }

    private static double sidak(double p,int m) {
        return -Math.expm1(m*Math.log1p(-p));
    }
}
