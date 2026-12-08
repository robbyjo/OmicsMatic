/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.hapne;

import java.util.Arrays;
import org.apache.commons.math3.analysis.MultivariateFunction;
import org.apache.commons.math3.optim.*;
import org.apache.commons.math3.optim.nonlinear.scalar.*;
import org.apache.commons.math3.optim.nonlinear.scalar.noderiv.BOBYQAOptimizer;
import org.apache.commons.math3.optim.univariate.*;

/** Expected IBD segment counts and signed, overdispersion-scaled Poisson deviance. */
public final class HapNeIbdModel {
    private HapNeIbdModel() {}
    public record Evaluation(double[][] expected,double[][] residual,double[] phi2,double loss) {}
    public record Fit(double[] ne,double penalty,Evaluation model,int evaluations) {}

    private static double primitive(double time,double u,double g,double a) {
        if (Double.isInfinite(time)) return 0;
        double h=2*u+g, hu=2*u+3*g, tg=time*g;
        double poly=(8*time*u*u*u*(-a+2*tg) + g*g*(2-a+2*tg)
                + 2*u*g*(3+tg)*(2-a+2*tg) - 8*u*u*(a+time*(a*g-g*(3+2*tg))))/(h*h*h);
        double healing=Math.exp(-2*tg)*a*(3*g+2*u*(2+2*time*u+3*tg))/(hu*hu)+poly;
        return Math.exp(-time*h)*(2*g*(1+time*h)/(h*h)+healing/2);
    }

    /** Expected count exceeding each length per haplotype pair and Morgan of region. */
    public static double[] survival(double[] edges,HapNeHistory history) {
        double[] result=new double[edges.length];
        for (int j=0;j<edges.length;j++) {
            double u=edges[j];
            if (!(u>0) || !Double.isFinite(u) || j>0 && u<=edges[j-1])
                throw new IllegalArgumentException("Bin boundaries must increase, in positive finite Morgans.");
            double value=0;
            for (int i=0;i<history.time.length;i++) {
                double start=history.time[i],end=i+1<history.time.length?history.time[i+1]:Double.POSITIVE_INFINITY;
                if (start==end) continue;
                double g=history.rate[i],a=history.alpha[i];
                double weight=Math.exp(-history.accumulated[i]+start*g);
                value+=weight*(primitive(start,u,g,a)-primitive(end,u,g,a));
            }
            if (!(value>0) || !Double.isFinite(value))
                throw new IllegalArgumentException("Unreportable expected sharing at "+u+" Morgans; inspect history and interval scale.");
            result[j]=value;
        }
        return result;
    }

    public static double[] dispersion(double[][] counts,double[] lengths) {
        int n=lengths.length;
        if (n<2 || n!=counts.length) throw new IllegalArgumentException("At least two regions are needed for empirical dispersion.");
        int bins=counts[0].length;
        double total=0;
        for (int i=0;i<n;i++) {
            if (!(lengths[i]>0)||!Double.isFinite(lengths[i])||counts[i].length!=bins)
                throw new IllegalArgumentException("Positive arm lengths and a common bin axis are required.");
            total+=lengths[i];
        }
        double[] phi2=new double[bins];
        for (int j=0;j<bins;j++) {
            double sum=0;
            for (double[] arm:counts) {
                if (!Double.isFinite(arm[j]) || arm[j]<0) throw new IllegalArgumentException("Segment counts must be finite and nonnegative.");
                sum+=arm[j];
            }
            double mean=0,square=0;
            for (int i=0;i<n;i++) {
                double prediction=Math.max(1/total,lengths[i]*sum/total);
                double residual=(counts[i][j]-prediction)/Math.sqrt(prediction);
                double diff=residual-mean;mean+=diff/(i+1);square+=diff*(residual-mean);
            }
            phi2[j]=square/(n-1);
        }
        return phi2;
    }

    public static Evaluation evaluate(double[][] counts,double[] lengths,double[] edges,int samples,
                                      double[] phi2,HapNeHistory history) {
        if (samples<1 || lengths.length==0 || counts.length!=lengths.length || edges.length!=phi2.length+1)
            throw new IllegalArgumentException("Invalid sample size, region axis or histogram intervals.");
        double pairs=(2.0*samples)*(2.0*samples-1)/2;
        double[] above=survival(edges,history);
        int n=counts.length,bins=phi2.length;double loss=0;
        double[][] expected=new double[n][bins], residual=new double[n][bins];
        for (int i=0;i<n;i++) {
            if (counts[i].length!=bins || !(lengths[i]>0) || !Double.isFinite(lengths[i]))
                throw new IllegalArgumentException("Invalid region or count axis.");
            for (int j=0;j<bins;j++) {
                double mu=(above[j]*lengths[i]-above[j+1]*lengths[i])*pairs;
                double y=counts[i][j];
                if (!(mu>0)||!Double.isFinite(mu)||!Double.isFinite(y)||y<0||!Double.isFinite(phi2[j])||phi2[j]<0)
                    throw new IllegalArgumentException("Nonfinite prediction, invalid observed count or dispersion.");
                double d=y==0?mu:y*Math.log(y/mu)-(y-mu);
                // Score is nonnegative analytically; roundoff can produce a tiny negative near equality.
                double signed=Math.signum(y-mu)*Math.sqrt(2*Math.max(0,d))/Math.max(1,Math.sqrt(phi2[j]));
                expected[i][j]=mu;residual[i][j]=signed;loss+=signed*signed;
            }
        }
        return new Evaluation(expected,residual,phi2.clone(),loss);
    }

    public static Fit constant(double[][] counts,double[] lengths,double[] edges,int samples,double[] phi2) {
        var solver=new BrentOptimizer(1e-11,1e-11);
        var f=new UnivariateObjectiveFunction(x->evaluate(counts,lengths,edges,samples,phi2,
                new HapNeHistory(new double[]{0},new double[]{Math.exp(x)})).loss);
        double lo=Math.log(HapNeHistory.MIN_NE),hi=Math.log(HapNeHistory.MAX_NE);
        var res=solver.optimize(new MaxEval(300),f,GoalType.MINIMIZE,new SearchInterval(lo,hi,Math.log(10000)));
        double best=res.getPoint();
        if (f.getObjectiveFunction().value(lo)<res.getValue()) best=lo;
        if (f.getObjectiveFunction().value(hi)<f.getObjectiveFunction().value(best)) best=hi;
        var ne=new double[]{Math.exp(best)};
        return new Fit(ne,0,evaluate(counts,lengths,edges,samples,phi2,new HapNeHistory(new double[]{0},ne)),solver.getEvaluations()+3);
    }

    public static double penalty(double[] knots,double[] logNe,double sigma2) {
        if (!(sigma2>0)||!Double.isFinite(sigma2)) throw new IllegalArgumentException("sigma2 must be positive and finite.");
        double sum=0;
        for (int i=1;i<knots.length;i++) {
            double dt=knots[i]-knots[i-1];
            if (!(dt>0)) throw new IllegalArgumentException("Knot times must strictly increase.");
            double growth=Math.expm1(Math.abs(logNe[i]-logNe[i-1])/dt);
            sum+=dt*growth*growth/(2*sigma2);
        }
        return sum;
    }

    /** Deterministic minimization of the released penalized loss at supplied knots. */
    public static Fit fitHistory(double[][] counts,double[] lengths,double[] edges,int samples,double[] phi2,
                                 double[] knots,double[] initial,double sigma2,int maxEvaluations) {
        if (knots.length<2||knots.length!=initial.length) throw new IllegalArgumentException("At least two time/size knots are required.");
        HapNeHistory.exponential(knots,initial);
        var x=Arrays.stream(initial).map(v->Math.log(Math.max(HapNeHistory.MIN_NE,Math.min(HapNeHistory.MAX_NE,v)))).toArray();
        double[] lo=new double[x.length],hi=new double[x.length];
        Arrays.fill(lo,Math.log(HapNeHistory.MIN_NE));Arrays.fill(hi,Math.log(HapNeHistory.MAX_NE));
        MultivariateFunction objective=theta->{
            double[] ne=Arrays.stream(theta).map(Math::exp).toArray();
            return evaluate(counts,lengths,edges,samples,phi2,HapNeHistory.exponential(knots,ne)).loss+penalty(knots,theta,sigma2);
        };
        var solver=new BOBYQAOptimizer(2*x.length+1,.5,1e-7);
        var best=solver.optimize(new MaxEval(maxEvaluations),new ObjectiveFunction(objective),
                GoalType.MINIMIZE,new InitialGuess(x),new SimpleBounds(lo,hi));
        double[] theta=best.getPoint(),ne=Arrays.stream(theta).map(Math::exp).toArray();
        return new Fit(ne,penalty(knots,theta,sigma2),evaluate(counts,lengths,edges,samples,phi2,HapNeHistory.exponential(knots,ne)),solver.getEvaluations());
    }
}
