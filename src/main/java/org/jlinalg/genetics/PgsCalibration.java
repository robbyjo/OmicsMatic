/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.io.IOException;
import java.util.Arrays;
import org.jlinalg.regression.RBfgs;

/** Gaussian mean and log-variance calibration as in P191 notebook h, cell 62. */
public final class PgsCalibration {
    private PgsCalibration() {}

    /** Coefficients are ordered intercept, PC1, ... for each component. */
    public record Model(double[] location, double[] logVariance, int used, int rank,
                        double loss, int evaluations, int gradients, int convergence) {
        private void check(double[] pcs) {
            if (pcs==null || pcs.length+1!=location.length)
                throw new IllegalArgumentException("Incorrect PC count");
            for (double value:pcs) if (!Double.isFinite(value))
                throw new IllegalArgumentException("Use finite principal components");
        }
        public double mean(double[] pcs) {
            check(pcs);
            return linear(location,0,pcs);
        }
        public double sd(double[] pcs) {
            check(pcs);
            double scale=Math.sqrt(Math.exp(linear(logVariance,0,pcs)));
            if (!(scale>0 && Double.isFinite(scale)))
                throw new IllegalArgumentException("Invalid fitted SD. Review PC range and score scale");
            return scale;
        }
        public double adjusted(double[] pcs,double score) {
            if (Double.isNaN(score)) return Double.NaN;
            double value=(score-mean(pcs))/sd(pcs);
            if (!Double.isFinite(value)) throw new IllegalArgumentException("Nonfinite adjusted score. Check the fitted model");
            return value;
        }
    }

    private static double linear(double[] par,int offset,double[] x) {
        double v=par[offset];
        for (int j=0;j<x.length;j++) v+=par[offset+1+j]*x[j];
        return v;
    }

    // R uses long accumulators for sum, mean and colSums. Compensate each independent sum.
    private static final class Sum {
        double total, error;
        void plus(double v) {
            double next=total+v;
            error+=Math.abs(total)>=Math.abs(v) ? (total-next)+v : (v-next)+total;
            total=next;
        }
        double value() {return total+error;}
    }

    private record Objective(double[][] pcs, double[] score, int width) {
        // Evaluate the notebook's expression, including the explicit exp and sqrt.
        // A nonfinite trial is rejected by the optimizer's line search.
        double loss(double[] theta) {
            var sum=new Sum();
            for (int i=0;i<score.length;i++) {
                if (Double.isNaN(score[i])) continue;
                double[] x=pcs[i];
                double d=score[i]-linear(theta,0,x);
                double variance=Math.exp(linear(theta,width,x));
                double term=Math.log(Math.sqrt(variance))+.5*d*d/variance;
                if (!Double.isFinite(term)) return Double.NaN;
                sum.plus(term);
            }
            return sum.value();
        }
        double[] gradient(double[] theta) throws IOException {
            var sums=new Sum[2*width];
            for (int j=0;j<sums.length;j++) sums[j]=new Sum();
            for (int i=0;i<score.length;i++) {
                if (Double.isNaN(score[i])) continue;
                double[] x=pcs[i];
                double d=score[i]-linear(theta,0,x);
                double variance=Math.exp(linear(theta,width,x));
                double g=-d/variance, h=.5-.5*d*d/variance;
                sums[0].plus(g);
                sums[width].plus(h);
                for (int j=1;j<width;j++) {
                    sums[j].plus(g*x[j-1]);
                    sums[width+j].plus(h*x[j-1]);
                }
            }
            var result=new double[sums.length];
            for (int j=0;j<sums.length;j++) {
                result[j]=sums[j].value();
                if (!Double.isFinite(result[j])) throw new IOException("Nonfinite calibration gradient. Review PC and raw score scales");
            }
            return result;
        }
    }

    /** Use finite PC columns without an intercept. NaN scores are omitted only for this model. */
    public static Model fit(double[][] pcs,double[] scores) throws IOException {
        if (pcs.length!=scores.length || scores.length<2 || pcs[0]==null)
            throw new IllegalArgumentException("Supply matching PCs and raw scores for at least two people");
        int p=pcs[0].length+1;
        if (p<2 || p>16) throw new IllegalArgumentException("Supply 1 to 15 principal components");
        int n=0;
        var sum=new Sum();
        double[][] cross=new double[p][p];
        for (int i=0;i<scores.length;i++) {
            double[] x=pcs[i];
            if (x==null || x.length!=p-1)
                throw new IllegalArgumentException("Inconsistent PC matrix");
            for (double v:x) if (!Double.isFinite(v)) throw new IllegalArgumentException("Use finite principal components");
            if (Double.isNaN(scores[i])) continue;
            if (!Double.isFinite(scores[i])) throw new IllegalArgumentException("Use finite raw scores or NA");
            n++;
            sum.plus(scores[i]);
            for (int j=1;j<p;j++) {
                double v=x[j-1];
                cross[j][0]+=v;
                for (int k=1;k<=j;k++) cross[j][k]+=v*x[k-1];
            }
        }
        if (n<2) throw new IllegalArgumentException("At least two nonmissing scores are needed per trait");
        double mean=sum.value()/n;
        var correction=new Sum();
        for (double y:scores) if (!Double.isNaN(y)) correction.plus(y-mean);
        mean+=correction.value()/n;
        var squared=new Sum();
        for (double y:scores) if (!Double.isNaN(y)) squared.plus((y-mean)*(y-mean));
        double variance=squared.value()/(n-1);
        if (!(variance>0 && Double.isFinite(variance)))
            throw new IllegalArgumentException("Raw scores require positive finite sample variance");
        // Rank is diagnostic only. Do not remove repeated PCs or change optimization coordinates.
        cross[0][0]=n;
        for (int j=0;j<p;j++) for (int k=0;k<=j;k++) {
            if (!Double.isFinite(cross[j][k])) throw new IllegalArgumentException("PC cross-products overflow. Check PC scale");
            cross[k][j]=cross[j][k];
        }
        double[] norm=new double[p];
        for (int j=0;j<p;j++) norm[j]=cross[j][j]==0 ? 1 : Math.sqrt(cross[j][j]);
        for (int j=0;j<p;j++) for (int k=0;k<p;k++) cross[j][k]=cross[j][k]/norm[j]/norm[k];
        double[] sv=new org.apache.commons.math3.linear.SingularValueDecomposition(
                new org.apache.commons.math3.linear.Array2DRowRealMatrix(cross,false)).getSingularValues();
        int rank=0;
        for (double s:sv) if (s>sv[0]*1e-10) rank++;
        var objective=new Objective(pcs,scores,p);
        double[] start=new double[2*p];
        start[0]=mean;
        start[p]=Math.log(variance);
        var fit=RBfgs.minimize(start,objective::loss,objective::gradient);
        double[] theta=fit.point();
        double loss=objective.loss(theta);
        if (!Double.isFinite(loss)) throw new IOException("Invalid final calibration loss. Check model conditioning");
        return new Model(Arrays.copyOf(theta,p),Arrays.copyOfRange(theta,p,2*p),n,rank,loss,
                fit.evaluations(),fit.gradients(),fit.status());
    }
}
