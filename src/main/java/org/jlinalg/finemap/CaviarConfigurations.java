/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.finemap;

import java.io.IOException;
import java.math.BigInteger;
import java.util.Arrays;

/** Exact causal subsets. Child configurations reuse the parent's Cholesky factor and forward solution. */
final class CaviarConfigurations {
    interface Visitor { void accept(int[] indices,int size,double logBf,double logWeight) throws IOException; }
    private final double[][] ld, factor, ldFactor;
    private final double[] z, solved;
    private final double variance, ridge, logOdds;
    private final int[] axis, indices;
    private final int limit;
    private final Visitor visitor;
    boolean linearOverflow;
    long nearSingular;

    CaviarConfigurations(double[][] ld,double[] z,int[] axis,int max,double variance,double ridge,
                         double logOdds,Visitor visitor) {
        this.ld=ld;this.z=z;this.axis=axis;this.variance=variance;this.ridge=ridge;
        this.logOdds=logOdds;this.visitor=visitor;
        limit=Math.min(max,axis.length);indices=new int[limit];factor=new double[limit][limit];solved=new double[limit];ldFactor=new double[limit][limit];
    }
    static BigInteger count(int n,int max) {
        BigInteger total=BigInteger.ONE, combinations=BigInteger.ONE;
        for (int k=1;k<=max;k++) {
            combinations=combinations.multiply(BigInteger.valueOf(n-k+1)).divide(BigInteger.valueOf(k));
            total=total.add(combinations);
        }
        return total;
    }
    void run() throws IOException {
        visitor.accept(indices,0,0,0);
        visit(0,0,0,0,true);
    }
    private void visit(int first,int depth,double parentLogDet,double parentQuadratic,boolean parentRegular) throws IOException {
        if (depth==limit) return;
        for (int i=first;i<axis.length;i++) {
            int variant=axis[i];
            indices[depth]=variant;
            double diag=1+variance*(ld[variant][variant]+ridge), innovation=z[variant];
            double[] row=factor[depth];
            boolean regular=parentRegular && regularLdPivot(depth,variant);
            if (!regular) nearSingular++;
            for (int j=0;j<depth;j++) {
                double cross=variance*ld[variant][indices[j]];
                for (int k=0;k<j;k++) cross-=row[k]*factor[j][k];
                row[j]=cross/factor[j][j];
                diag-=row[j]*row[j];
                innovation-=row[j]*solved[j];
            }
            if (!(diag>0) || !Double.isFinite(diag))
                throw new IllegalArgumentException("Invalid configuration covariance. Check the LD matrix and signed variant order.");
            row[depth]=Math.sqrt(diag);solved[depth]=innovation/row[depth];
            double logDet=parentLogDet+Math.log(diag);
            double quadratic=parentQuadratic+solved[depth]*solved[depth];
            double exponent=0.5*variance*quadratic, logBf=exponent-0.5*logDet;
            if (!Double.isFinite(logBf)) throw new IllegalArgumentException("Z score exceeds the representable log Bayes factor range");
            linearOverflow|=exponent>Math.log(Double.MAX_VALUE);
            visitor.accept(indices,depth+1,logBf,logBf+(depth+1)*logOdds);
            visit(i+1,depth+1,logDet,quadratic,regular);
        }
    }
    // The original routines invert the selected LD submatrix. The equivalent low-rank formula
    // has a finite limit for exactly dependent variants; identify this distinction in the report.
    private boolean regularLdPivot(int depth,int variant) {
        double[] row=ldFactor[depth];
        double pivot=ld[variant][variant]+ridge;
        for (int j=0;j<depth;j++) {
            double x=ld[variant][indices[j]];
            for (int k=0;k<j;k++) x-=row[k]*ldFactor[j][k];
            row[j]=x/ldFactor[j][j];
            pivot-=row[j]*row[j];
        }
        if (pivot < -1e-6) throw new IllegalArgumentException("An enumerated LD submatrix is indefinite. Re-estimate signed LD using a common sample and matching alleles.");
        if (pivot<=32*Math.ulp(1.0)*(depth+1)) return false;
        row[depth]=Math.sqrt(pivot);
        return true;
    }
    static double[] emptyLogMass(int n) {
        double[] x=new double[n]; Arrays.fill(x,Double.NEGATIVE_INFINITY);return x;
    }
    static double plus(double a,double b) {
        if (a==Double.NEGATIVE_INFINITY) return b;
        if (b==Double.NEGATIVE_INFINITY) return a;
        double high=Math.max(a,b);
        return high+Math.log1p(Math.exp(Math.min(a,b)-high));
    }
    static double sum(double[] values,int start) {
        double total=Double.NEGATIVE_INFINITY;
        for (int i=start;i<values.length;i++) total=plus(total,values[i]);
        return total;
    }
}
