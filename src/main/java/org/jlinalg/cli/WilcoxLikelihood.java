/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import org.apache.commons.math3.analysis.integration.gauss.GaussIntegrator;
import org.apache.commons.math3.analysis.integration.gauss.GaussIntegratorFactory;

/** Conditional carrier likelihood in Wilcox et al., AJHG 2025, supplementary methods pp. 3-5. */
final class WilcoxLikelihood {
    private static final double END=64;
    private static final GaussIntegrator RULE=new GaussIntegratorFactory().legendre(16);

    record Counts(int n0,int n1,int n2,int n3,int c0,int c1,int c2,int c3) {
        Counts {
            if (c0<0 || c1<0 || c2<0 || c3<0 || c0>n0 || c1>n1 || c2>n2 || c3>n3)
                throw new IllegalArgumentException("Carrier counts must lie between zero and the stratum totals");
            if (n0+n1*1L==0 || n2+n3*1L==0)
                throw new IllegalArgumentException("Supply both controls and cases for every included stratum");
        }
        double size() { return n0+(double)n1+n2+n3; }
        double carriers() { return c0+(double)c1+c2+c3; }
        double exposure() { return (.5*n1+n2+1.5*n3)/size(); }

        double logLR(double b) {
            double x=Math.expm1(b);
            return c1*Math.log1p(.5*x)+c2*b+c3*Math.log1p(1.5*x)-carriers()*Math.log1p(exposure()*x);
        }

        double slopeBound(double a,double b,boolean upper) {
            double r=exposure();
            double denomAt=(r<1)==upper ? a : b;
            return c1/(1+Math.exp(upper ? -b : -a)) + c2 + c3/(1-Math.exp(upper ? -a : -b)/3)
                    - carriers()/(1+(1/r-1)*Math.exp(-denomAt));
        }

        double frrIncrement(double b) {
            if (carriers()==0) return 0;
            double t=Math.expm1(b), p=.5*carriers()/(size()+t*(n2+(double)n3));
            return p*t*t/Math.pow(1+2*p*t,2);
        }
    }
    record Pair(Counts female,Counts male) {}
    record Moments(double logBF,double beta,double rr,double increment) {}
    private record Point(double b,double logMass) {}
    private final Counts female;
    private final Counts[] strata;
    private final double[] nodes, mass;
    private final double tail, decline;
    private final boolean empty;

    WilcoxLikelihood(Pair counts) {
        female=counts.female();
        strata=java.util.stream.Stream.of(female,counts.male()).filter(Objects::nonNull).toArray(Counts[]::new);
        if (strata.length==0) throw new IllegalArgumentException("Missing sex strata");
        decline=Arrays.stream(strata).mapToDouble(Counts::c0).sum();
        empty=Arrays.stream(strata).allMatch(s -> s.carriers()==0);
        tail=logLR(END);
        var q=new ArrayList<Point>();
        if (!empty) {
            // Conservative upper bound and a sampled lower bound on the maximum for each
            // panel. Include the slow exp(beta) moment as well as the fastest allowed prior.
            for (int i=0;i<END;i++) panel(q,i,i+1,0);
        }
        mass=new double[q.size()];
        nodes=new double[q.size()];
        for (int i=0;i<nodes.length;i++) {
            nodes[i]=q.get(i).b();
            mass[i]=q.get(i).logMass();
        }
    }

    double logLR(double b) {
        double value=0;
        for (var s:strata) value+=s.logLR(b);
        return value;
    }

    private void panel(List<Point> q,double a,double b,int depth) {
        double lo=0,hi=0;
        for (var s:strata) {
            lo+=s.slopeBound(a,b,false);
            hi+=s.slopeBound(a,b,true);
        }
        double width=b-a;
        double bound=Math.min(logLR(a)+Math.max(0,hi)*width,logLR(b)-Math.min(0,lo)*width);
        // Compare with earlier points under the slowest decay and later ones under
        // the fastest decay. These comparisons bound every rate used by the optimizer.
        if (bound+b < -65) return;
        if (width*Math.max(Math.abs(lo-50),Math.abs(hi+1))>14) {
            if (depth>40) throw new ArithmeticException("Unable to resolve the likelihood peak");
            double mid=(a+b)/2;
            if (bound+b < logLR(a)+a-65 || bound-50*a < logLR(b)-50*b-65) return;
            // Also compare to nearby points outside this interval for very large counts.
            for (double step=width;step<2*END;step*=2) {
                double left=Math.max(0,a-step), right=Math.min(END,b+step);
                if (bound+b < logLR(left)+left-65 || bound-50*a < logLR(right)-50*right-65) return;
            }
            panel(q,a,mid,depth+1);
            panel(q,mid,b,depth+1);
        } else {
            for (int j=0;j<RULE.getNumberOfPoints();j++) {
                double x=a+.5*width*(RULE.getPoint(j)+1);
                q.add(new Point(x,logLR(x)+Math.log(.5*width*RULE.getWeight(j))));
            }
        }
    }

    double logBF(double eta) { return integrate(eta,false).logBF; }
    Moments moments(double eta) { return integrate(eta,true); }

    private Moments integrate(double eta, boolean moments) {
        if (!(eta>=.05 && eta<=50)) throw new IllegalArgumentException("Choose eta between 0.05 and 50");
        if (empty) return new Moments(0,1/eta,eta<=1 ? Double.POSITIVE_INFINITY : eta/(eta-1),
                female==null ? Double.NaN : 0);
        // Above END the log likelihood has slope -sum(c0) to double precision.
        // Integrate that tail analytically, including the possible divergent RR moment.
        double rate=eta+decline;
        double tailMass=tail-eta*END-Math.log(rate), peak=tailMass;
        for (int i=0;i<nodes.length;i++) peak=Math.max(peak,mass[i]-eta*nodes[i]);
        double total=Math.exp(tailMass-peak), beta=0, rr=0, frr=0;
        if (moments) {
            beta=total*(END+1/rate);
            rr=rate<=1 ? Double.POSITIVE_INFINITY : total*Math.exp(END)*rate/(rate-1);
            if (female==null) frr=Double.NaN;
            else if (female.carriers()!=0)
                frr=rate<=1 ? Double.POSITIVE_INFINITY : total*female.frrIncrement(END)*rate/(rate-1);
        }
        for (int i=0;i<nodes.length;i++) {
            double x=nodes[i], p=Math.exp(mass[i]-eta*x-peak);
            total+=p;
            if (moments) {
                beta+=p*x;
                rr+=p*Math.exp(x);
                if (female!=null) frr+=p*female.frrIncrement(x);
            }
        }
        return new Moments(Math.log(eta)+peak+Math.log(total),beta/total,rr/total,frr/total);
    }
}
