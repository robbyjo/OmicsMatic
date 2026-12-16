/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import jdistlib.ChiSquare;

/** Robust GEM 1.1 score tests for independent samples. Design matrices are column arrays. */
final class GemGwasModel {
    record Result(double marginal, double variance, double[] effects, double[][] covariance,
                  double statM, double statI, double pM, double pI, double pJ) {}

    static final class Singular extends IOException {
        private static final long serialVersionUID = 1L;
        Singular(String part) { super("Singular or unstable " + part); }
    }

    private final double[][] x;
    private final double[] weights, residual, squares;
    private final double[][] nullFactor;
    private final int nAdjust, nTest;
    private final boolean binary;

    GemGwasModel(double[][] design, double[] y, int adjust, int test, boolean binary) throws IOException {
        this.binary = binary;
        x = design;
        nAdjust = adjust;
        nTest = test;
        weights = new double[y.length];
        residual = new double[y.length];
        squares = new double[y.length];
        if (y.length <= x.length + 1 + adjust + test)
            throw new IOException("More complete matched samples are needed for these interaction terms");
        Arrays.fill(weights,1);
        double[] beta = solve(factor(gram(x,weights), "null design. Check covariates and constants"), cross(x,y));
        boolean converged = !binary;
        for (int iter=0;;iter++) {
            for (int i=0;i<y.length;i++) {
                double eta = 0;
                for (int j=0;j<x.length;j++) eta += x[j][i]*beta[j];
                double mu = binary ? 1/(1+Math.exp(-eta)) : eta;
                if (binary) weights[i] = mu*(1-mu);
                if (!Double.isFinite(mu) || weights[i] <= 0)
                    throw new IOException("Invalid null predictions. Check for separation or extreme covariates");
                residual[i] = y[i]-mu;
                squares[i] = residual[i]*residual[i];
            }
            if (converged) break;
            if (iter==100) throw new IOException("Logistic null did not converge. Check scaling and separation");
            double[] change = solve(factor(gram(x,weights),"logistic information"),cross(x,residual));
            double max = 0;
            for (int j=0;j<x.length;j++) {
                max = Math.max(max, Math.abs(change[j]));
                beta[j] += change[j];
            }
            converged = max <= 1e-7;
        }
        double center = Arrays.stream(y).average().orElseThrow();
        double variation = Arrays.stream(y).map(v -> (v-center)*(v-center)).sum();
        if (!(Arrays.stream(squares).sum()>1e-24*variation)) throw new IOException("No null residual variation");
        nullFactor = factor(gram(x,weights),"null information");
    }

    Result test(double[] g, double mean) throws IOException {
        int q = 1+nAdjust;
        double[][] z = new double[q+nTest][g.length];
        for (int i=0;i<g.length;i++) {
            // Release 1.1 fills missing cells with the mean *after* weighting observed genotypes.
            double value = Double.isNaN(g[i]) ? (binary ? mean/weights[i] : mean) : g[i];
            z[0][i] = value;
            for (int j=1;j<z.length;j++) z[j][i] = value*x[j][i];
        }
        for (double[] col : z) residualize(col,x,nullFactor);
        double denom = dot(z[0],z[0],weights);
        double marginal = dot(z[0],residual,null)/denom;
        double variance = dot(z[0],z[0],squares)/(denom*denom);
        if (!Double.isFinite(marginal) || !(variance>0 && Double.isFinite(variance)))
            throw new Singular("marginal test");
        double[][] nuisance = Arrays.copyOf(z,q);
        double[][] base = factor(gram(nuisance,weights),"adjustment interactions");
        double[][] a = Arrays.copyOfRange(z,q,z.length);
        for (double[] col : a) residualize(col,nuisance,base);
        double[][] info = factor(gram(a,weights),"tested interactions");
        double[] effects = solve(info,cross(a,residual));

        // V = inverse(A'WA) A' diag(r^2) A inverse(A'WA). The residual r comes
        // from the null model, not from a regression refitted for each SNP.
        double[][] v = gram(a,squares);
        for (int j=0;j<nTest;j++) v[j] = solve(info,v[j]);
        for (int j=0;j<nTest;j++) {
            double[] col = new double[nTest];
            for (int i=0;i<nTest;i++) col[i] = v[i][j];
            double[] solved = solve(info,col);
            for (int i=0;i<nTest;i++) v[i][j] = solved[i];
        }
        double m = marginal*marginal/variance;
        double interaction = dot(effects,solve(factor(v,"sandwich covariance"),effects),null);
        return new Result(marginal,variance,effects,v,m,interaction,
                tail(m,1),tail(interaction,nTest),tail(m+interaction,nTest+1));
    }

    private static double tail(double stat, int df) throws Singular {
        if (!Double.isFinite(stat) || stat<0) throw new Singular("Wald statistic");
        if (stat==0) return Double.NaN; // Explicit upstream behavior.
        double p = ChiSquare.cumulative(stat,df,false,false);
        if (!(p>=0 && p<=1)) throw new Singular("chi-square probability");
        return p;
    }

    private void residualize(double[] target, double[][] design, double[][] factor) throws Singular {
        double before = dot(target,target,weights);
        double[] rhs = new double[design.length];
        for (int j=0;j<design.length;j++) rhs[j] = dot(design[j],target,weights);
        double[] b = solve(factor,rhs);
        for (int j=0;j<design.length;j++)
            for (int i=0;i<target.length;i++) target[i] -= b[j]*design[j][i];
        if (!(dot(target,target,weights)>1e-13*before)) throw new Singular("residualized genotype or interaction");
    }

    private static double dot(double[] u, double[] v, double[] w) {
        double value = 0;
        for (int i=0;i<u.length;i++) value += u[i]*v[i]*(w==null ? 1 : w[i]);
        return value;
    }

    private static double[] cross(double[][] a, double[] b) {
        double[] r = new double[a.length];
        for (int i=0;i<r.length;i++) r[i] = dot(a[i],b,null);
        return r;
    }

    private static double[][] gram(double[][] a, double[] w) {
        double[][] m = new double[a.length][a.length];
        for (int i=0;i<a.length;i++) for (int j=0;j<=i;j++)
            m[i][j] = m[j][i] = dot(a[i],a[j],w);
        return m;
    }

    private static double[][] factor(double[][] a, String part) throws Singular {
        double[][] l = new double[a.length][a.length];
        for (int i=0;i<a.length;i++) for (int j=0;j<=i;j++) {
            double v = a[i][j];
            for (int k=0;k<j;k++) v -= l[i][k]*l[j][k];
            if (!Double.isFinite(v) || (i==j && !(v>1e-13*a[i][i]))) throw new Singular(part);
            l[i][j] = i==j ? Math.sqrt(v) : v/l[j][j];
        }
        return l;
    }

    private static double[] solve(double[][] l, double[] rhs) throws Singular {
        double[] b = rhs.clone();
        for (int i=0;i<b.length;i++) {
            for (int j=0;j<i;j++) b[i] -= l[i][j]*b[j];
            b[i] /= l[i][i];
        }
        for (int i=b.length-1;i>=0;i--) {
            for (int j=i+1;j<b.length;j++) b[i] -= l[j][i]*b[j];
            b[i] /= l[i][i];
            if (!Double.isFinite(b[i])) throw new Singular("linear solve");
        }
        return b;
    }
}
