/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import org.apache.commons.math3.analysis.MultivariateFunction;
import org.apache.commons.math3.optim.*;
import org.apache.commons.math3.optim.nonlinear.scalar.*;
import org.apache.commons.math3.optim.nonlinear.scalar.noderiv.BOBYQAOptimizer;
import org.apache.commons.math3.optim.univariate.*;
import org.jlinalg.cli.WilcoxLikelihood.Pair;

/** Profile the mixture proportions at every rate. Optimize the null independently. */
final class WilcoxFit {
    private static final double LOW=Math.log(.05), HIGH=Math.log(50);
    private static double rate(double log) { return Math.max(.05,Math.min(50,Math.exp(log))); }
    record Single(double alpha, double eta, double logLik) {}
    record Joint(double eta1, double eta2, WilcoxJoint.Result result) {}
    final String trait;
    final List<String> genes;
    final WilcoxLikelihood[] models;
    private final int[] which;
    private final WilcoxLikelihood[] distinct;
    private final Map<Double,double[]> cache=new LinkedHashMap<>() {
        @Override protected boolean removeEldestEntry(Map.Entry<Double,double[]> e) { return size()>12; }
    };

    WilcoxFit(String trait,List<String> genes,Map<String,Pair> counts) {
        this.trait=trait;
        this.genes=genes;
        models=new WilcoxLikelihood[genes.size()];
        which=new int[models.length];
        Map<Pair,Integer> index=new HashMap<>();
        var unique=new ArrayList<WilcoxLikelihood>();
        for (int i=0;i<models.length;i++) {
            var pair=counts.get(genes.get(i));
            which[i]=index.computeIfAbsent(pair,p -> { unique.add(new WilcoxLikelihood(p)); return unique.size()-1; });
            models[i]=unique.get(which[i]);
        }
        distinct=unique.toArray(WilcoxLikelihood[]::new);
    }

    double[] evidence(double eta) {
        return cache.computeIfAbsent(eta,r -> {
            double[] x=new double[distinct.length], out=new double[which.length];
            for (int j=0;j<x.length;j++) x[j]=distinct[j].logBF(r);
            for (int j=0;j<out.length;j++) out[j]=x[which[j]];
            return out;
        });
    }

    static double logMixture(double alpha,double logBF) {
        if (alpha==0) return 0;
        if (alpha==1) return logBF;
        double a=Math.log1p(-alpha), b=Math.log(alpha)+logBF;
        return Math.max(a,b)+Math.log1p(Math.exp(-Math.abs(a-b)));
    }

    Single evaluate(double eta, Double given) {
        double[] logs=evidence(eta);
        double alpha=given==null ? WilcoxJoint.weight(logs) : given;
        double ll=0, correction=0;
        for (double b:logs) {
            double u=logMixture(alpha,b)-correction, sum=ll+u;
            correction=(sum-ll)-u;
            ll=sum;
        }
        return new Single(alpha,eta,ll);
    }

    Single maximize() {
        // Refine every grid maximum. Always check both rate endpoints and alpha zero.
        int steps=28;
        Single best=evaluate(2.4,null);
        double[] ll=new double[steps+1];
        double dx=(HIGH-LOW)/steps;
        for (int i=0;i<=steps;i++) {
            Single f=evaluate(rate(LOW+dx*i),null);
            ll[i]=f.logLik;
            if (ll[i]>best.logLik) best=f;
        }
        for (int i=0;i<=steps;i++) {
            if (ll[i]<=0 || (i>0 && ll[i]<ll[i-1]) || (i<steps && ll[i]<ll[i+1])) continue;
            double t=LOW+i*dx;
            var peak=new BrentOptimizer(1e-11,1e-10).optimize(
                    new MaxEval(150), GoalType.MAXIMIZE,
                    new UnivariateObjectiveFunction(q -> evaluate(rate(q),null).logLik),
                    new SearchInterval(Math.max(LOW,t-dx),Math.min(HIGH,t+dx)));
            if (peak.getValue()>best.logLik) best=evaluate(rate(peak.getPoint()),null);
        }
        return best;
    }

    static Joint joint(WilcoxFit a, WilcoxFit b, Single x, Single y, String mode) {
        boolean free=mode.equals("full");
        MultivariateFunction objective=u -> {
            var left=a.evidence(rate(u[0]));
            var right=b.evidence(rate(u[1]));
            return free ? WilcoxJoint.profile(left,right) : WilcoxJoint.profile(left,right,x.alpha,y.alpha);
        };
        double[] optimum={Math.log(x.eta),Math.log(y.eta)};
        if (!mode.equals("fixed")) {
            double best=objective.value(optimum);
            double[] grid={LOW,-1,0,1,2,HIGH};
            double[] seed=optimum;
            for (double u:grid) for (double v:grid) {
                double[] candidate={u,v};
                double ll=objective.value(candidate);
                if (ll>best) { best=ll; optimum=candidate; }
            }
            for (double[] initial:new double[][]{seed,optimum}) {
                var maximum=new BOBYQAOptimizer(5,.3,1e-8).optimize(new MaxEval(400),
                        GoalType.MAXIMIZE, new ObjectiveFunction(objective), new InitialGuess(initial),
                        new SimpleBounds(new double[]{LOW,LOW},new double[]{HIGH,HIGH}));
                if (maximum.getValue()>best) { best=maximum.getValue(); optimum=maximum.getPoint(); }
            }
        }
        double r1=rate(optimum[0]), r2=rate(optimum[1]);
        var left=a.evidence(r1);
        var right=b.evidence(r2);
        var fit=free ? WilcoxJoint.fit(left,right) : WilcoxJoint.fixed(left,right,x.alpha,y.alpha);
        double nullLL=x.logLik+y.logLik;
        if (fit.logLik()+1e-7<nullLL) throw new ArithmeticException("Joint fit below its independent null");
        double stat=2*Math.max(0,fit.logLik()-nullLL);
        double p=jdistlib.ChiSquare.cumulative(stat,1,false,false);
        return new Joint(r1,r2,new WilcoxJoint.Result(fit.pi(),fit.logLik(),nullLL,stat,p,fit.posterior()));
    }
}
