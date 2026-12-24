/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import jdistlib.Normal;
import org.apache.commons.math3.analysis.integration.gauss.GaussIntegrator;
import org.apache.commons.math3.analysis.integration.gauss.GaussIntegratorFactory;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.CholeskyDecomposition;
import org.apache.commons.math3.random.SobolSequenceGenerator;

/** Centered Gaussian cone probabilities for the two SBAT directions. */
final class RegenieChiBar {
    private RegenieChiBar() {}

    static final int MAX_RANK = 35;

    // Positive diagonal scaling leaves the signs and conditional orthant probabilities unchanged.
    private static double[][] correlation(double[][] a) throws IOException {
        int n = a.length;
        double[][] r = new double[n][n];
        for (int i = 0; i < n; i++) {
            if (a[i] == null || a[i].length != n || !(a[i][i] > 0 && Double.isFinite(a[i][i])))
                throw new IOException("Invalid SBAT covariance diagonal or dimensions");
            r[i][i] = 1;
            for (int j = 0; j < i; j++) {
                double scale = Math.sqrt(a[i][i]) * Math.sqrt(a[j][j]);
                double x = a[i][j] / scale, y = a[j][i] / scale;
                if (!(Math.abs(x-y) <= 1e-9 && Math.abs((x+y)/2) < 1))
                    throw new IOException("Invalid SBAT covariance or linearly dependent masks");
                r[i][j] = r[j][i] = (x+y)/2;
            }
        }
        return r;
    }

    private static CholeskyDecomposition factor(double[][] m) throws IOException {
        try {
            return new CholeskyDecomposition(new Array2DRowRealMatrix(m, false), 1e-12, 0);
        } catch (IllegalArgumentException ex) {
            throw new IOException("SBAT requires a positive definite mask covariance", ex);
        }
    }

    // The single-threaded upstream fit shares one mt19937_64 stream across
    // genes and subgroups. Use unsigned multiply-high rejection for bounded draws.
    static final class Subsets {
        private final long[] state = new long[312];
        private int offset = state.length;

        Subsets(long seed) {
            state[0] = seed;
            for (int i = 1; i < state.length; i++) {
                long x = state[i-1];
                state[i] = 6364136223846793005L * (x ^ (x >>> 62)) + i;
            }
        }

        long next() {
            if (offset == state.length) {
                for (int i = 0; i < state.length; i++) {
                    long x = (state[i] & ~0x7fffffffL) | (state[(i+1)%312] & 0x7fffffffL);
                    state[i] = state[(i+156)%312] ^ (x >>> 1) ^ ((x & 1) == 0 ? 0 : 0xb5026f5aa96619e9L);
                }
                offset = 0;
            }
            long x = state[offset++];
            x ^= (x >>> 29) & 0x5555555555555555L;
            x ^= (x << 17) & 0x71d67fffeda60000L;
            x ^= (x << 37) & 0xfff7eee000000000L;
            return x ^ (x >>> 43);
        }

        int nextInt(int bound) {
            long x, threshold = Long.remainderUnsigned(-(long)bound, bound);
            do { x = next(); } while (Long.compareUnsigned(x*bound, threshold) < 0);
            return (int)(Math.multiplyHigh(x, bound) + (x < 0 ? bound : 0));
        }
    }

    /** Ascending degrees of freedom, including the atom at zero. */
    static double[] weights(double[][] gram, int draws, Subsets rng) throws IOException {
        int n = gram.length;
        if (n < 1 || n > MAX_RANK || draws < 1 || draws > 1024)
            throw new IOException("SBAT requires rank 1 to " + MAX_RANK + " and --sbat-draws 1 to 1024");
        double[][] g = correlation(gram);
        double[][] v = correlation(factor(g).getSolver().getInverse().getData());
        long all = (1L << n) - 1;
        double[] w = new double[n+1];
        boolean[] sampled = new boolean[n+1];
        w[0] = orthant(g);
        w[n] = orthant(v);
        double fixed = w[0] + w[n], estimated = 0;
        // C(35,17) = 4,537,567,650. The recurrence also needs the product before division.
        long total = 1;
        for (int k = 1; k < n; k++) {
            total = total * (n-k+1) / k;
            sampled[k] = total > draws;
            long count = Math.min(total, draws);
            long bits = (1L << k) - 1;
            for (long i = 0; i < count; i++) {
                if (sampled[k]) {
                    // Floyd sampling, without replacement within a draw.
                    bits = 0;
                    for (int j = n-k; j < n; j++) {
                        long bit = 1L << rng.nextInt(j+1);
                        bits |= (bits & bit) == 0 ? bit : 1L << j;
                    }
                }
                // V_SS conditional on T equals the inverse principal block G_SS^{-1}.
                w[k] += inverseOrthant(g, bits) * inverseOrthant(v, all ^ bits);
                if (!sampled[k]) {
                    long low = bits & -bits, next = bits + low;
                    bits = next | (((bits ^ next) >>> 2) / low);
                }
            }
            w[k] *= (double)total / count;
            if (sampled[k]) estimated += w[k];
            else fixed += w[k];
        }
        int largest = 0;
        for (int k = 0; k <= n; k++) {
            if (sampled[k]) w[k] *= (1 - fixed) / estimated;
            if (w[k] > w[largest]) largest = k;
        }
        w[largest] += 1 - Arrays.stream(w).sum();
        for (double p : w) if (!(p >= 0 && p <= 1))
            throw new IOException("Unstable SBAT weights. Inspect mask dependence and increase --sbat-draws.");
        return w;
    }

    private static double inverseOrthant(double[][] src, long bits) throws IOException {
        int n = Long.bitCount(bits);
        if (n == 1) return .5;
        double[][] block = new double[n][n];
        int i = 0;
        for (long a = bits; a != 0; a &= a-1) {
            int j = 0;
            int row = Long.numberOfTrailingZeros(a);
            for (long b = bits; b != 0; b &= b-1)
                block[i][j++] = src[row][Long.numberOfTrailingZeros(b)];
            i++;
        }
        return orthant(correlation(factor(block).getSolver().getInverse().getData()));
    }

    private static final GaussIntegrator QUAD = new GaussIntegratorFactory().legendre(32, 0, Math.PI/2);

    private static double orthant(double[][] r) throws IOException {
        int n = r.length;
        if (n == 1) return .5;
        if (n == 2) return .25 + Math.asin(r[0][1]) / (2*Math.PI);
        if (n == 3) return .125 + (Math.asin(r[0][1]) + Math.asin(r[0][2]) + Math.asin(r[1][2])) / (4*Math.PI);
        if (n > 5) return genz(r);
        // Plackett's derivative along I + t(R-I). t = sin(theta) softens the endpoint.
        double p = Math.scalb(1.0, -n);
        double[][] c = new double[n-2][n-2];
        int[] keep = new int[n-2];
        for (int i = 1; i < n; i++) for (int j = 0; j < i; j++) {
            if (r[i][j] == 0) continue;
            int m = 0;
            for (int a = 0; a < n; a++) if (a != i && a != j) keep[m++] = a;
            for (int h = 0; h < QUAD.getNumberOfPoints(); h++) {
                double angle = QUAD.getPoint(h), t = Math.sin(angle);
                double u = t*r[i][j], det = 1-u*u;
                // Covariance conditional on both differentiated coordinates being zero.
                for (int a = 0; a < m; a++) {
                    int x = keep[a];
                    double l = t*t*(r[x][i]-u*r[x][j])/det;
                    double b = t*t*(r[x][j]-u*r[x][i])/det;
                    for (int d = 0; d <= a; d++) {
                        int y = keep[d];
                        c[a][d] = c[d][a] = (a == d ? 1 : t*r[x][y]) - l*r[y][i] - b*r[y][j];
                    }
                }
                p += QUAD.getWeight(h)*Math.cos(angle)*r[i][j]*orthant(correlation(c))/(2*Math.PI*Math.sqrt(det));
            }
        }
        return p > 0 && p < .5 ? p : genz(r);
    }

    private static final class Points {
        static final double[][] SOBOL = new double[2048][];
        static {
            var generator = new SobolSequenceGenerator(MAX_RANK - 1);
            generator.nextVector(); // skip the corner
            for (int i = 0; i < SOBOL.length; i++) SOBOL[i] = generator.nextVector();
        }
    }

    /** Genz conditioning transform with a fixed, antithetic Sobol rule. */
    private static double genz(double[][] r) throws IOException {
        double[][] l = factor(r).getL().getData();
        double[] z = new double[r.length];
        double sum = 0;
        for (double[] point : Points.SOBOL) for (int side = 0; side <= 1; side++) {
            double mass = .5, width = .5;
            for (int i = 1; i < r.length && mass > 0; i++) {
                double u = side == 0 ? point[i-1] : 1-point[i-1];
                z[i-1] = Normal.quantile(Math.max(Double.MIN_NORMAL, u * width), 0, 1, false, false);
                double mean = 0;
                for (int j = 0; j < i; j++) mean += l[i][j] * z[j];
                width = Normal.cumulative(mean / l[i][i], 0, 1, true, false);
                mass *= width;
            }
            sum += mass;
        }
        return sum / (2*Points.SOBOL.length);
    }
}
