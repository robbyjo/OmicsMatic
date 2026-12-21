/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.List;
import java.util.function.ToDoubleFunction;
import jdistlib.math.opt.Optimization;

/**
 * Minimizes the negative expected log likelihood on the log-scale coordinates.
 * Follows R 4.6 stats::optim (stats/R/optim.R and stats/src/optim.c) and the
 * Nash variable-metric method used by R Core's vmmin (src/appl/optim.c).
 */
final class LineModelsOptim {
    private static final double RELATIVE = Math.sqrt(Math.ulp(1.0));
    private static final double DIFFERENCE = .001;
    private static final int LIMIT = 100;

    private LineModelsOptim() {}

    static double[] minimize(double[] start, ToDoubleFunction<double[]> fn,
                             List<String> warnings) throws IOException {
        if (start.length==0) throw new IOException("Supply at least one initial log scale");
        for (double x:start)
            if (!Double.isFinite(x)) throw new IOException("Check the initial scales. Use positive finite values");
        if (start.length==1) return new double[]{commonScale(fn,warnings)};
        return separateScales(start.clone(),fn,warnings);
    }

    private static double commonScale(ToDoubleFunction<double[]> fn,List<String> warnings) throws IOException {
        // optim(method="Brent") passes reltol to optimize(), ignoring the starting point.
        double optimum=Optimization.optimize(x -> {
            double val=fn.applyAsDouble(new double[]{x});
            if (Double.isFinite(val)) return val;
            warn(warnings,"Brent replaced a nonfinite trial objective with a finite extreme. Check the input scales and standard errors.");
            return val==Double.NEGATIVE_INFINITY ? -Double.MAX_VALUE : Double.MAX_VALUE;
        }, Math.log(1e-6), Math.log(1e6), RELATIVE, 1000);
        if (!Double.isFinite(optimum) || !Double.isFinite(fn.applyAsDouble(new double[]{optimum})))
            throw new IOException("No finite common-scale objective. Check the heritability estimates and standard errors");
        return optimum;
    }

    private static void warn(List<String> warnings,String message) {
        if (!warnings.contains(message)) warnings.add(message);
    }

    private static double[] gradient(double[] point,ToDoubleFunction<double[]> fn) throws IOException {
        double[] shifted=point.clone(), result=new double[point.length];
        for (int i=0;i<point.length;i++) {
            shifted[i]=point[i]+DIFFERENCE;
            double plus=fn.applyAsDouble(shifted);
            shifted[i]=point[i]-DIFFERENCE;
            double minus=fn.applyAsDouble(shifted);
            shifted[i]=point[i];
            result[i]=(plus-minus)/(2*DIFFERENCE);
            if (!Double.isFinite(result[i]))
                throw new IOException("Nonfinite BFGS derivative for log scale "+(i+1)+". Check scales and standard errors");
        }
        return result;
    }

    private static double dot(double[] x,double[] y) {
        double sum=0;
        for (int i=0;i<x.length;i++) sum+=x[i]*y[i];
        return sum;
    }

    private static double[] product(double[][] matrix,double[] v) {
        double[] result=new double[v.length];
        for (int i=0;i<v.length;i++) result[i]=dot(matrix[i],v);
        return result;
    }

    /** Inverse BFGS rank-two update. Nonpositive curvature requests a restart. */
    private static boolean update(double[][] h,double[] step,double[] gradientChange) {
        double curvature=dot(step,gradientChange);
        if (!(curvature>0)) return false;
        double[] hy=product(h,gradientChange);
        double coefficient=1+dot(hy,gradientChange)/curvature;
        for (int i=0;i<step.length;i++) {
            for (int j=0;j<=i;j++) {
                double delta=coefficient*step[i]*step[j]-hy[i]*step[j]-step[i]*hy[j];
                h[j][i]=h[i][j]=h[i][j]+delta/curvature;
            }
        }
        return true;
    }

    private static double[] separateScales(double[] point,ToDoubleFunction<double[]> fn,
                                            List<String> warnings) throws IOException {
        int size=point.length;
        double value=fn.applyAsDouble(point);
        if (!Double.isFinite(value))
            throw new IOException("Nonfinite initial BFGS objective. Check scales and standard errors");
        double[] g=gradient(point,fn);
        double[][] h=null;
        int sinceReset=0;
        // R counts the initial gradient as iteration 1. A failed step with a
        // learned inverse Hessian gets one more attempt from the identity.
        for (int gradients=1;gradients<LIMIT;) {
            if (sinceReset==0) {
                h=new double[size][size];
                for (int i=0;i<size;i++) h[i][i]=1;
            }
            double[] direction=product(h,g);
            for (int i=0;i<size;i++) direction[i]=-direction[i];
            double slope=dot(direction,g);
            if (!Double.isFinite(slope))
                throw new IOException("Nonfinite BFGS direction. Check scales and standard errors");
            if (slope<0) {
                double[] trial=new double[size];
                double length=1, score=value;
                boolean moved;
                while (true) {
                    moved=false;
                    for (int i=0;i<size;i++) {
                        trial[i]=point[i]+length*direction[i];
                        moved|=10+trial[i]!=10+point[i];
                    }
                    if (!moved) break;
                    score=fn.applyAsDouble(trial);
                    if (Double.isFinite(score) && score<=value+slope*length*.0001) break;
                    length*=.2;
                }
                point=trial;
                boolean progress=Math.abs(score-value)>RELATIVE*(Math.abs(value)+RELATIVE);
                if (moved || !progress) value=score;
                if (moved && progress) {
                    double[] next=gradient(point,fn), change=new double[size];
                    for (int i=0;i<size;i++) {
                        direction[i]*=length;
                        change[i]=next[i]-g[i];
                    }
                    sinceReset=update(h,direction,change) ? sinceReset+1 : 0;
                    if (sinceReset>2*size) sinceReset=0;
                    g=next;
                    gradients++;
                    continue;
                }
                // A small accepted improvement still changes the returned point.
                // The restart uses the existing gradient, as in vmmin.
            }
            if (sinceReset==0) return point;
            sinceReset=0;
        }
        warn(warnings,"BFGS reached 100 iterations in a scale update. Check the fitted scales and convergence before interpreting probabilities.");
        return point;
    }
}
