/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import jdistlib.Normal;

/** Quantitative, no-extra-covariate model in Crawford et al. (2017), MAPIT1_Normal. */
final class MapitNormal {
    record Fit(double estimate, double se, double p, double pve) {}
    private final int n, m;
    private final double[][] gram, k, g;

    MapitNormal(double[][] x) throws IOException {
        n = x.length;
        m = x[0].length;
        // A full symmetric Gram matrix and two work arrays, all reused across markers.
        Runtime rt = Runtime.getRuntime();
        long available = rt.maxMemory() - (rt.totalMemory() - rt.freeMemory());
        if (24.0*n*n + 256.0*n > available)
            throw new VariantScoreAnalysis.Unavailable("Increase the Java heap for the three dense sample matrices");
        gram = new double[n][n];
        k = new double[n][n];
        g = new double[n][n];
        for (int j = 0; j < m; j++) {
            double mean = 0, ss = 0;
            for (double[] row : x) mean += row[j];
            mean /= n;
            for (double[] row : x) {
                row[j] -= mean;
                ss += row[j]*row[j];
            }
            if (!(ss > 0)) throw new IOException("Zero variance marker at index " + (j+1));
            double sd = Math.sqrt(ss/(n-1));
            for (double[] row : x) row[j] /= sd;
        }
        for (int i = 0; i < n; i++) {
            for (int j = 0; j <= i; j++) gram[i][j] = gram[j][i] = dot(x[i],x[j]);
        }
    }

    private static double dot(double[] a, double[] b) {
        double v = 0;
        for (int i = 0; i < a.length; i++) v += a[i]*b[i];
        return v;
    }

    // Remove the intercept and the standardized focal SNP, whose squared norm is n-1.
    private void project(double[] a, double[] x) {
        double mean = 0;
        for (double v : a) mean += v;
        mean /= n;
        double slope = dot(a,x)/(n-1);
        for (int i = 0; i < n; i++) a[i] -= mean + slope*x[i];
    }

    private void project(double[][] a, double[] x) {
        for (double[] row : a) project(row,x);
        double[] col = new double[n];
        for (int j = 0; j < n; j++) {
            for (int i = 0; i < n; i++) col[i] = a[i][j];
            project(col,x);
            for (int i = 0; i < n; i++) a[i][j] = col[i];
        }
    }

    // Pivoted solve for the three variance components and the epistasis contrast S^-1 e1.
    private static void solve(double[][] a) throws IOException {
        double scale = Math.max(a[0][0],Math.max(a[1][1],a[2][2]));
        for (int j = 0; j < 3; j++) {
            int best = j;
            for (int i = j+1; i < 3; i++) if (Math.abs(a[i][j]) > Math.abs(a[best][j])) best = i;
            double[] swap = a[j]; a[j] = a[best]; a[best] = swap;
            double d = a[j][j];
            if (!(Math.abs(d) > 1e-13*scale))
                throw new IOException("Singular MAPIT moment system. Check variant diversity and sample count");
            for (int l = j; l < 5; l++) a[j][l] /= d;
            for (int i = 0; i < 3; i++) {
                if (i == j) continue;
                double f = a[i][j];
                for (int l = j; l < 5; l++) a[i][l] -= f*a[j][l];
            }
        }
    }

    Fit test(double[] x, double[] trait) throws IOException {
        double[] y = trait.clone();
        project(y,x);
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < n; j++) {
                double product = x[i]*x[j];
                k[i][j] = (gram[i][j] - product)/(m-1);
                g[i][j] = product*k[i][j];
            }
        }
        project(k,x);
        project(g,x);
        // The projected matrices lie in the residual subspace, so tr(MKc) = tr(Kc).
        double[][] a = new double[3][5];
        for (int i = 0; i < n; i++) {
            a[0][0] += dot(g[i],g[i]);
            a[0][1] += dot(g[i],k[i]);
            a[1][1] += dot(k[i],k[i]);
            a[0][2] += g[i][i];
            a[1][2] += k[i][i];
            a[0][3] += y[i]*dot(g[i],y);
            a[1][3] += y[i]*dot(k[i],y);
        }
        a[1][0] = a[0][1]; a[2][0] = a[0][2]; a[2][1] = a[1][2];
        a[2][2] = n-2;
        a[2][3] = dot(y,y);
        a[0][4] = 1;
        solve(a);
        double[] z = new double[n];
        for (int i = 0; i < n; i++) z[i] = a[0][4]*dot(g[i],y) + a[1][4]*dot(k[i],y) + a[2][4]*y[i];
        double sigma = a[0][3], omega = a[1][3], tau = a[2][3], v = 0;
        for (int i = 0; i < n; i++) v += z[i]*(sigma*dot(g[i],z) + omega*dot(k[i],z) + tau*z[i]);
        double se = Math.sqrt(2*v);
        double p = 2*Normal.cumulative(-Math.abs(sigma/se),0,1,true,false);
        return new Fit(sigma,se,p,sigma/(sigma+omega+tau));
    }
}
