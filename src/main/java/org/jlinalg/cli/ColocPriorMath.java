/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;

/** Two distinct operations. See coloc R/sensitivity.R and R/claudia.R (combine.abf). */
final class ColocPriorMath {
    private ColocPriorMath() {}

    record Priors(double p1, double p2, double p12) {
        Priors {
            if (!(p1>0 && p2>0 && p12>0 && p1<1 && p2<1 && p12<1 && p1*p2>0))
                throw new IllegalArgumentException("Require positive priors below one and a representable p1*p2");
        }
        double[] hypotheses(int n) {
            double a=n*p1, b=n*p2, c=(double)n*(n-1)*p1*p2, d=n*p12;
            return new double[]{1-(a+b+c+d),a,b,c,d};
        }
        double[] factors() {
            return new double[]{1,p1,p2,p1*p2,p12};
        }
    }

    record Point(Priors snp, double[] prior, double[] posterior, boolean pass, String status) {}

    static List<Priors> sensitivity(Priors original, int steps) {
        double low=original.p1()*original.p2(), high=Math.min(original.p1(),original.p2());
        if (original.p12()<low || original.p12()>high)
            throw new IllegalArgumentException("Require p1*p2 <= p12 <= min(p1,p2) for sensitivity");
        // The published function actually uses min(p1,p1), then prior.snp2hyp rejects p12 > p2.
        if (original.p1()>original.p2())
            throw new IllegalArgumentException("coloc sensitivity uses p1 as the upper bound, exceeding p2. "
                    +"Check trait order or use an explicit recombination grid for a different calculation");
        var grid=new ArrayList<Priors>(steps);
        double start=Math.log10(low), span=Math.log10(high)-start;
        for (int j=0;j<steps;j++) {
            double p=j==0 ? low : j==steps-1 ? high : Math.pow(10,start+span*j/(steps-1));
            grid.add(new Priors(original.p1(),original.p2(),p));
        }
        return grid;
    }

    static List<Priors> p219() {
        // Conditional sharing of skin eQTLs with mQTLs, not a fixed-p1,p2 sensitivity grid.
        double a=13550.0/5275301, b=63976.0/5253496;
        var grid=new ArrayList<Priors>();
        for (double f : new double[]{.10,.25,.50,.75}) {
            double shared=a*f;
            grid.add(new Priors(a-shared,b-shared,shared));
        }
        return grid;
    }

    static Point evaluate(ColocPriorInput.Row row, Priors next, boolean source, ColocPriorRule rule) {
        double[] from=source ? row.original().hypotheses(row.n()) : row.original().factors();
        double[] to=source ? next.hypotheses(row.n()) : next.factors();
        if (from[0]==0 || from[3]==0)
            throw new IllegalArgumentException("Zero baseline hypothesis prior. Check variant count and priors");
        double[] pp=new double[5];
        double sum=0;
        if (!source) {
            // Scaling by log weights avoids losing a small nonzero posterior before division.
            double max=Double.NEGATIVE_INFINITY;
            for (int i=0;i<5;i++) {
                pp[i]=Math.log(row.pp()[i])+Math.log(to[i])-Math.log(from[i]);
                max=Math.max(max,pp[i]);
            }
            for (int i=0;i<5;i++) sum+=pp[i]=Math.exp(pp[i]-max);
        } else for (int i=0;i<5;i++) {
            // Preserve the R operation order, including subnormal values in published summaries.
            pp[i]=row.pp()[i]*to[i]/from[i];
            sum+=pp[i];
        }
        if (sum==0 || !Double.isFinite(sum) || (!source && sum<0))
            throw new IllegalArgumentException("Undefined posterior normalization. Check probabilities and priors");
        boolean invalid=sum<0;
        for (int i=0;i<5;i++) {
            pp[i]/=sum;
            if (!Double.isFinite(pp[i])) throw new IllegalArgumentException("Nonfinite posterior");
            invalid|=pp[i]<0 || pp[i]>1;
        }
        String status=invalid ? "INVALID_POSTERIOR" : from[0]<0 ? "INVALID_BASE_PRIOR"
                : to[0]<0 ? "INVALID_GRID_PRIOR" : "OK";
        return new Point(next,source ? to : null,pp,rule.test(pp),status);
    }
}
