/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.regression;

import java.io.IOException;
import java.util.function.ToDoubleFunction;

/**
 * Unconstrained BFGS with the default stopping and restart rules of R stats::optim.
 * Shared by log-scale line models (numerical derivatives) and PGS calibration
 * (analytical derivatives). See R 4.6.1 src/appl/optim.c, vmmin.
 */
public final class RBfgs {
    private RBfgs() {}
    private static final double RELATIVE=Math.sqrt(Math.ulp(1.0));
    private static final int LIMIT=100;

    @FunctionalInterface
    public interface Gradient {
        /** Provide a fresh gradient of the same dimension as the trial point. */
        double[] at(double[] point) throws IOException;
    }

    /** Status 1 means the maximum number of gradients was reached. */
    public record Fit(double[] point, double value, int evaluations, int gradients, int status) {}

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

    /** Fit with unit parameter scales. Nonfinite trial values cause backtracking. */
    public static Fit minimize(double[] start, ToDoubleFunction<double[]> fn, Gradient gradient) throws IOException {
        if (start.length==0) throw new IllegalArgumentException("Empty parameter vector");
        double[] point=start.clone();
        int size=point.length;
        double value=fn.applyAsDouble(point);
        if (!Double.isFinite(value))
            throw new IOException("Nonfinite initial BFGS objective. Check parameter and input scales");
        double[] g=gradient.at(point);
        int evaluations=1;
        double[][] h=null;
        int sinceReset=0;
        // R counts the initial gradient as iteration 1. A failed step with a
        // learned inverse Hessian gets one more attempt from the identity.
        int gradients=1;
        while (gradients<LIMIT) {
            if (sinceReset==0) {
                h=new double[size][size];
                for (int i=0;i<size;i++) h[i][i]=1;
            }
            double[] direction=product(h,g);
            for (int i=0;i<size;i++) direction[i]=-direction[i];
            double slope=dot(direction,g);
            if (!Double.isFinite(slope))
                throw new IOException("Nonfinite BFGS direction. Check parameter and input scales");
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
                    evaluations++;
                    if (Double.isFinite(score) && score<=value+slope*length*.0001) break;
                    length*=.2;
                }
                point=trial;
                boolean progress=Math.abs(score-value)>RELATIVE*(Math.abs(value)+RELATIVE);
                if (moved || !progress) value=score;
                if (moved && progress) {
                    double[] next=gradient.at(point), change=new double[size];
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
            if (sinceReset==0) return new Fit(point,value,evaluations,gradients,0);
            sinceReset=0;
        }
        return new Fit(point,value,evaluations,gradients,1);
    }
}
