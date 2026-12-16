/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;

import static org.jlinalg.cli.SparseRemlData.Panel;

/** Sparse relative graph with exact within-component inverses and a global fixed-effect projection. */
final class SparseRemlFit {
    enum Model {
        AE("additive","residual"),
        AAE("additive","nonadditive","residual"),
        AME("additive","assortative","residual"),
        ACE("additive","shared","residual");

        final String[] names;
        Model(String... names) { this.names = names; }
        boolean inTotal(int k) { return this != AME || k != 1; }
        double second(double g) {
            return switch (this) {
                case AAE -> g*g;
                case AME -> g*Math.log(g)/Math.log(0.5);
                case ACE -> 1;
                default -> throw new IllegalStateException();
            };
        }
    }

    record Step(double logLik, double[] components) {}
    record Fit(double[] components, double[][] covariance, double[] beta, List<Step> steps) {}

    private static final class Block {
        final int[] id;
        final int size;
        final double[][] kernel;
        final double[] inverse;
        Block(int[] ids, int k) {
            id = ids;
            size = ids.length;
            kernel = new double[k][size*size];
            inverse = new double[size*size];
            for (int i = 0; i < size; i++) kernel[k-1][i*size+i] = 1;
        }
        double prepare(double[] theta) throws IOException {
            for (int i = 0; i < inverse.length; i++) {
                double value = 0;
                for (int k = 0; k < theta.length; k++) value += theta[k]*kernel[k][i];
                inverse[i] = value;
            }
            return invert(inverse,size,"family covariance");
        }
    }

    private final List<Block> blocks;
    private final double[] y;
    private final double[][] x;
    private final int n, p, k;

    SparseRemlFit(Panel data, Model model) throws IOException {
        x = data.x();
        y = data.y();
        n = y.length;
        p = x[0].length;
        k = model.names.length;
        long squares = 0;
        for (int[] ids : data.families()) squares += (long)ids.length*ids.length;
        long largest = (long)data.largest()*data.largest();
        double bytes = 8.0*((k+1)*squares+k*largest+2.0*n*p+(k+3.0)*p*p);
        if (largest > Integer.MAX_VALUE || (long)p*p > Integer.MAX_VALUE
                || bytes > Runtime.getRuntime().maxMemory()*0.65)
            throw new IOException("Insufficient heap for connected family blocks and fixed effects. "
                    + "Check GRM connectivity and increase -Xmx. Largest component " + data.largest());
        var group = new Block[n];
        int[] index = new int[n];
        blocks = new ArrayList<>(data.families().length);
        for (int[] family : data.families()) {
            var b = new Block(family,k);
            blocks.add(b);
            for (int i = 0; i < family.length; i++) {
                group[family[i]] = b;
                index[family[i]] = i;
            }
        }
        for (var edge : data.edges()) {
            var b = group[edge.i()];
            int i = index[edge.i()], j = index[edge.j()];
            int a = i*b.size+j, c = j*b.size+i;
            b.kernel[0][a] = b.kernel[0][c] = edge.g();
            if (k == 3) b.kernel[1][a] = b.kernel[1][c] = model.second(edge.g());
        }
    }

    Fit fit(boolean reml, int maxIter, double tolerance) throws IOException {
        double mean = Arrays.stream(y).average().orElseThrow();
        double variance = Arrays.stream(y).map(v -> (v-mean)*(v-mean)).sum()/(n-1);
        if (!(variance > 0) || !Double.isFinite(variance)) throw new IOException("Rescale quantitative trait");
        double[] theta = new double[k];
        Arrays.fill(theta,variance/n);
        theta[k-1] = variance*(1-(k-1.0)/n);
        List<Step> history = new ArrayList<>();
        double previous = Double.NaN;
        double[][] q = new double[n][p];
        double[] py = new double[n];
        for (int it = 1; it <= maxIter; it++) {
            // q = V^-1 X. Estimate one beta for the entire sample, including singletons.
            double[] xtq = new double[p*p], qty = new double[p];
            double logDet = 0;
            for (Block b : blocks) {
                logDet += b.prepare(theta);
                for (int i = 0; i < b.size; i++) {
                    int a = b.id[i];
                    double[] row = q[a];
                    Arrays.fill(row,0);
                    py[a] = 0;
                    for (int j = 0; j < b.size; j++) {
                        int c = b.id[j];
                        double weight = b.inverse[i*b.size+j];
                        py[a] += weight*y[c];
                        axpy(row,weight,x[c]);
                    }
                    for (int u = 0; u < p; u++) {
                        qty[u] += x[a][u]*py[a];
                        for (int v = 0; v < p; v++) xtq[u*p+v] += x[a][u]*row[v];
                    }
                }
            }
            double fixedLogDet = invert(xtq,p,"fixed effects. Remove constant or collinear covariates");
            double[] beta = multiply(xtq,qty);
            double quadratic = 0;
            for (int i = 0; i < n; i++) {
                py[i] -= dot(q[i],beta);
                quadratic += (y[i]-dot(x[i],beta))*py[i];
            }
            double logLik = -0.5*(logDet+quadratic+(reml ? fixedLogDet : 0));
            if (!Double.isFinite(logLik)) throw new IOException("Non-finite likelihood. Check trait and covariance");
            history.add(new Step(logLik,theta));
            double[] score = new double[k], info = new double[k*k];
            accumulate(reml,q,py,xtq,score,info);
            double[] next = theta.clone();
            boolean converged = Math.abs(logLik-previous) < tolerance;
            // The reference takes one EM step, then scores. It returns the update after the last
            // likelihood evaluation, with fixed effects and information evaluated before that update.
            if (it == 1) {
                for (int j = 0; j < k; j++) next[j] += 2*score[j]*theta[j]*theta[j]/n;
            } else {
                invert(info,k,"component information. Check GRM diversity or simplify --model");
                axpy(next,1,multiply(info,score));
            }
            for (double value : next) if (!Double.isFinite(value)) throw new IOException("Non-finite component update");
            if (converged) {
                for (Block b : blocks) b.prepare(next);
                double[][] cov = new double[k][k];
                for (int i = 0; i < k; i++) System.arraycopy(info,i*k,cov[i],0,k);
                return new Fit(next,cov,beta,history);
            }
            previous = logLik;
            theta = next;
        }
        throw new IOException("No likelihood convergence after " + maxIter
                + " iterations. Check model identifiability and --max-iterations");
    }

    private void accumulate(boolean reml, double[][] q, double[] py, double[] xtq,
                            double[] score, double[] info) {
        // K_j are the covariance derivatives. r_j = K_j P y.
        double[][] qtr = new double[k][p];
        double[] traceAdjustment = new double[k];
        for (Block b : blocks) {
            int m = b.size;
            double[][] r = new double[k][m];
            double[][] products = new double[k][reml ? m : m*m];
            for (int j = 0; j < k; j++) {
                double[] h = b.kernel[j];
                for (int i = 0; i < m; i++) {
                    int a = b.id[i];
                    for (int l = 0; l < m; l++) {
                        int c = b.id[l];
                        double value = h[i*m+l];
                        if (value == 0) continue;
                        r[j][i] += value*py[c];
                        score[j] -= 0.5*b.inverse[i*m+l]*value;
                        if (reml) {
                            traceAdjustment[j] += value*bilinear(q[a],xtq,q[c]);
                        } else {
                            for (int u = 0; u < m; u++) products[j][u*m+l] += b.inverse[u*m+i]*value;
                        }
                    }
                    score[j] += 0.5*r[j][i]*py[a];
                    if (reml) axpy(qtr[j],r[j][i],q[a]);
                }
                if (reml) products[j] = multiply(b.inverse,r[j]);
            }
            for (int j = 0; j < k; j++) {
                for (int l = j; l < k; l++) {
                    // The authors' ML scoring matrix uses a Frobenius product, including
                    // when the derivative and covariance do not commute.
                    info[j*k+l] += 0.5*dot(reml ? r[j] : products[j],products[l]);
                }
            }
        }
        for (int j = 0; j < k; j++) {
            score[j] += 0.5*traceAdjustment[j];
            for (int l = j; l < k; l++) {
                if (reml) info[j*k+l] -= 0.5*bilinear(qtr[j],xtq,qtr[l]);
                info[l*k+j] = info[j*k+l];
            }
        }
    }

    private static double dot(double[] a, double[] b) {
        double sum = 0;
        for (int i = 0; i < a.length; i++) sum += a[i]*b[i];
        return sum;
    }

    private static void axpy(double[] y, double factor, double[] x) {
        for (int i = 0; i < y.length; i++) y[i] += factor*x[i];
    }

    private static double[] multiply(double[] a, double[] x) {
        int n = x.length;
        double[] result = new double[n];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) result[i] += a[i*n+j]*x[j];
        return result;
    }

    private static double bilinear(double[] x, double[] a, double[] y) {
        int n = x.length;
        double sum = 0;
        for (int i = 0; i < n; i++)
            for (int j = 0; j < n; j++) sum += x[i]*a[i*n+j]*y[j];
        return sum;
    }

    /** Overwrite one symmetric block with its inverse and return the log determinant. */
    private static double invert(double[] a, int n, String label) throws IOException {
        double logDet = 0;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j <= i; j++) {
                double t = a[i*n+j];
                for (int l = 0; l < j; l++) t -= a[i*n+l]*a[j*n+l];
                if (i == j) {
                    if (!Double.isFinite(t) || t <= Math.abs(a[i*n+i])*1e-13)
                        throw new IOException("Singular or non-positive-definite " + label);
                    a[i*n+i] = Math.sqrt(t);
                    logDet += Math.log(t);
                } else a[i*n+j] = t/a[j*n+j];
            }
        }
        // Invert the lower triangular factor one column at a time.
        for (int j = 0; j < n; j++) {
            a[j*n+j] = 1/a[j*n+j];
            for (int i = j+1; i < n; i++) {
                double sum = 0;
                for (int l = j; l < i; l++) sum += a[i*n+l]*a[l*n+j];
                a[i*n+j] = -sum/a[i*n+i];
            }
        }
        for (int i = 0; i < n; i++) {
            for (int j = i; j < n; j++) {
                double sum = 0;
                for (int l = j; l < n; l++) sum += a[l*n+i]*a[l*n+j];
                a[i*n+j] = sum;
            }
        }
        for (int i = 0; i < n; i++)
            for (int j = 0; j < i; j++) a[i*n+j] = a[j*n+i];
        return logDet;
    }
}
