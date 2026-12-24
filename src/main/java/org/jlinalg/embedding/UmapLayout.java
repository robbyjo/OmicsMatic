/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.embedding;

import java.util.Arrays;
import java.util.HashSet;
import org.jlinalg.stats.NumpyRandomState;

/** Serial, seeded UMAP optimization of a symmetric CSR graph. */
public final class UmapLayout {
    private UmapLayout() {}

    public record Curve(double a, double b) {}
    public record Result(double[][] initial, double[][] coordinates, int retainedEdges) {}

    public static int defaultEpochs(int observations) {
        return observations <= 10_000 ? 500 : 200;
    }

    /** Least squares on 300 samples of the target distance curve, using log parameters. */
    public static Curve curve(double minDist, double spread) {
        if (!(minDist >= 0 && minDist <= spread && spread > 0 && Double.isFinite(3*spread)))
            throw new IllegalArgumentException("Require 0 <= --min-dist <= --spread and positive spread");
        // Preserve the 0.5.3/SciPy 1.11.4 default fit to reduce drift in early updates.
        if (spread == 1 && minDist == 0.1) return new Curve(1.5769434603129946, 0.8950608779132312);
        double u = 0, v = 0, lambda = 1e-3;
        // Fit in units of spread, so extreme scales do not change conditioning.
        for (int iter = 0; iter < 100; iter++) {
            double[] t = moments(u, v, minDist/spread);
            double aa = t[1] + lambda, ab = t[2], bb = t[3] + lambda;
            double det = aa*bb - ab*ab;
            double du = (bb*t[4] - ab*t[5])/det, dv = (aa*t[5] - ab*t[4])/det;
            if (Math.max(Math.abs(du), Math.abs(dv)) < 1e-10) break;
            if (moments(u+du, v+dv, minDist/spread)[0] < t[0]) {
                u += du;
                v += dv;
                lambda = Math.max(1e-12, lambda/4);
            } else lambda *= 10;
        }
        double b = Math.exp(v), a = Math.exp(u - 2*b*Math.log(spread));
        if (!(a > 0 && Double.isFinite(a))) throw new IllegalArgumentException("Rescale --spread and --min-dist");
        return new Curve(a, b);
    }

    private static double[] moments(double u, double v, double cutoff) {
        double[] t = new double[6];
        for (int i = 1; i < 300; i++) {
            double x = i*3.0/299, z = 2*Math.exp(v)*Math.log(x);
            double y = 1/(1+Math.exp(u+z)), r = y - Math.exp(Math.min(0, cutoff-x));
            double p = y*(1-y), q = p*z;
            t[0] += r*r;
            t[1] += p*p;
            t[2] += p*q;
            t[3] += q*q;
            t[4] += p*r;
            t[5] += q*r;
        }
        return t;
    }

    public record Options(int dimensions, int epochs, long seed, String init, Curve curve,
                          double learningRate, int negativeSampleRate, double repulsion) {
        public Options {
            if (dimensions != 2 && dimensions != 3 || epochs < 2 || seed < 0 || seed > 0xffffffffL
                    || negativeSampleRate < 1 || !(learningRate > 0 && repulsion > 0)
                    || curve == null || !(curve.a > 0 && curve.b > 0)
                    || !Double.isFinite(curve.a + curve.b + learningRate + repulsion))
                throw new IllegalArgumentException("Check dimensions, epochs, uint32 seed and positive layout parameters");
            if (!"random".equals(init) && !"spectral".equals(init) && !"supplied".equals(init))
                throw new IllegalArgumentException("--init must be spectral, random or supplied");
        }
    }

    public static Result fit(int[] offsets, int[] columns, double[] weights, Options o, double[][] supplied) {
        int n = offsets.length - 1;
        if (n < 3 || offsets[0] != 0 || offsets[n] != columns.length || columns.length != weights.length
                || columns.length == 0) throw new IllegalArgumentException("Need a graph with >=3 observations and edges");
        float max = 0;
        for (int i = 0; i < n; i++) {
            if (offsets[i] > offsets[i+1] || offsets[i+1] > columns.length)
                throw new IllegalArgumentException("Invalid CSR offsets");
            for (int p = offsets[i]; p < offsets[i+1]; p++) {
                int j = columns[p];
                if (j < 0 || j >= n || i == j || (p > offsets[i] && j <= columns[p-1])
                        || !((float)weights[p] > 0 && weights[p] <= 1))
                    throw new IllegalArgumentException("Expected sorted unique non-self graph edges with weights in (0,1]");
                max = Math.max(max, (float)weights[p]);
            }
        }
        float cutoff = max/(o.epochs > 10 ? o.epochs : defaultEpochs(n));
        int[] row = new int[n+1];
        for (int i = 0; i < n; i++) {
            row[i+1] = row[i];
            for (int p = offsets[i]; p < offsets[i+1]; p++) {
                int j = columns[p];
                int q = Arrays.binarySearch(columns, offsets[j], offsets[j+1], i);
                if (q < 0 || weights[q] != weights[p]) throw new IllegalArgumentException("Expected symmetric graph");
                if ((float)weights[p] >= cutoff) row[i+1]++;
            }
        }
        int[] col = new int[row[n]];
        double[] w = new double[row[n]];
        for (int k = 0, p = 0; p < weights.length; p++) {
            if ((float)weights[p] < cutoff) continue;
            col[k] = columns[p];
            w[k++] = (float)weights[p];
        }
        var random = new NumpyRandomState(o.seed);
        float[][] points = start(row, col, w, o, supplied, random);
        double[][] initial = copy(points);
        optimize(row, col, w, max, points, points, o, o.epochs, random);
        double[][] result = copy(points);
        for (int i = 0; i < n; i++) if (row[i] == row[i+1]) Arrays.fill(result[i], Double.NaN);
        return new Result(initial, result, col.length/2);
    }

    private static double[][] copy(float[][] x) {
        double[][] result = new double[x.length][x[0].length];
        for (int i = 0; i < x.length; i++) for (int j = 0; j < x[i].length; j++) {
            if (!Float.isFinite(x[i][j])) throw new IllegalArgumentException("Layout overflow. Check inputs and learning rate");
            result[i][j] = x[i][j];
        }
        return result;
    }

    private static float[][] start(int[] row, int[] col, double[] w, Options o, double[][] supplied,
                                   NumpyRandomState rng) {
        int n = row.length-1, d = o.dimensions;
        float[][] x = new float[n][d];
        if ((supplied != null) != o.init.equals("supplied"))
            throw new IllegalArgumentException("Use --init supplied and --initial together");
        switch (o.init) {
            case "random" -> {
                for (float[] r : x) for (int j = 0; j < d; j++) r[j] = (float)(20*rng.uniform()-10);
            }
            case "spectral" -> {
                double[][] raw = UmapSpectral.initialize(row, col, w, d, o.seed);
                double scale = 0;
                for (double[] r : raw) for (double a : r) scale = Math.max(scale, Math.abs(a));
                if (!(scale > 0)) throw new IllegalArgumentException("Degenerate spectral basis. Use --init random");
                for (int i = 0; i < n; i++) for (int j = 0; j < d; j++)
                    x[i][j] = (float)(raw[i][j]*(10/scale)) + (float)(rng.normal()*1e-4);
            }
            case "supplied" -> {
                if (supplied.length != n) throw new IllegalArgumentException("Wrong number of initial positions");
                var unique = new HashSet<String>();
                for (int i = 0; i < n; i++) {
                    if (supplied[i].length != d) throw new IllegalArgumentException("Wrong initial dimensions");
                    for (int j = 0; j < d; j++) x[i][j] = (float)supplied[i][j] + 0f;
                    unique.add(Arrays.toString(x[i]));
                }
                if (unique.size() != n) {
                    if ((long)n*n*d > 200_000_000)
                        throw new IllegalArgumentException("Supply unique initial positions for large graphs");
                    double mean = 0;
                    for (int i = 0; i < n; i++) {
                        double best = Double.POSITIVE_INFINITY;
                        for (int j = 0; j < n; j++) if (i != j) best = Math.min(best, distance(x[i], x[j]));
                        mean += Math.sqrt(best)/n;
                    }
                    if (!(mean > 0)) throw new IllegalArgumentException("Supply distinct positions or use --init random");
                    for (float[] r : x) for (int j = 0; j < d; j++) r[j] += (float)(rng.normal()*mean*0.001);
                }
            }
            default -> throw new AssertionError();
        }
        for (int j = 0; j < d; j++) {
            float lo = Float.POSITIVE_INFINITY, hi = Float.NEGATIVE_INFINITY;
            for (float[] r : x) { lo = Math.min(lo, r[j]); hi = Math.max(hi, r[j]); }
            if (!(hi > lo && Float.isFinite(hi-lo)))
                throw new IllegalArgumentException("Each initial axis needs a finite range. Try --init random");
            for (float[] r : x) r[j] = 10f*(r[j]-lo)/(hi-lo);
        }
        return x;
    }

    private static float distance(float[] x, float[] y) {
        float d = 0;
        for (int j = 0; j < x.length; j++) {
            float v = x[j] - y[j];
            d += v*v;
        }
        return d;
    }

    // Tausworthe stream with signed 64-bit state and signed 32-bit output.
    private static final class Sampler {
        private long x, y, z;
        Sampler(NumpyRandomState rng) {
            x = draw(rng); y = draw(rng); z = draw(rng);
        }
        private static long draw(NumpyRandomState rng) {
            long r;
            do { r = Integer.toUnsignedLong(rng.nextInt()); } while (r > 4294967292L);
            return r - 2147483647L;
        }
        int next(int n) {
            long mask = 0xffffffffL;
            x = (((x & 4294967294L) << 12) & mask) ^ ((((x << 13) & mask) ^ x) >> 19);
            y = (((y & 4294967288L) << 4) & mask) ^ ((((y << 2) & mask) ^ y) >> 25);
            z = (((z & 4294967280L) << 17) & mask) ^ ((((z << 3) & mask) ^ z) >> 11);
            return Math.floorMod((int)(x ^ y ^ z), n);
        }
    }

    // Shared training and projection schedule. Only training has a single mutable vertex set.
    static void optimize(int[] row, int[] col, double[] w, float max, float[][] x,
                         float[][] reference, Options o, int epochs, NumpyRandomState rng) {
        boolean training = x == reference;
        var sampler = new Sampler(rng);
        double[] step = new double[w.length], positive = new double[w.length], negative = new double[w.length];
        for (int p = 0; p < w.length; p++) {
            step[p] = epochs/(epochs*((float)w[p]/max));
            positive[p] = step[p];
            negative[p] = step[p]/o.negativeSampleRate;
        }
        double a = o.curve.a, b = o.curve.b, alpha = o.learningRate;
        for (int epoch = 0; epoch < epochs; epoch++) {
            for (int i = 0; i < x.length; i++) for (int p = row[i]; p < row[i+1]; p++) {
                if (positive[p] > epoch) continue;
                float[] u = x[i], v = reference[col[p]];
                float d = distance(u, v);
                if (d > 0) {
                    double c = -2*a*b*Math.pow(d, b-1)/(1+a*Math.pow(d,b));
                    for (int j = 0; j < u.length; j++) {
                        double delta = alpha*clip(c*(u[j]-v[j]));
                        u[j] = (float)(u[j] + delta);
                        if (training) v[j] = (float)(v[j] - delta);
                    }
                }
                positive[p] += step[p];
                double dt = step[p]/o.negativeSampleRate;
                int count = (int)((epoch-negative[p])/dt);
                for (int s = 0; s < count; s++) {
                    int k = sampler.next(reference.length);
                    float[] target = reference[k];
                    float squared = distance(u, target);
                    // A query and a reference row can have the same ordinal but different positions.
                    if (k == i && squared == 0) continue;
                    double c = squared > 0 ? 2*o.repulsion*b/((0.001+squared)*(1+a*Math.pow(squared,b))) : 0;
                    for (int j = 0; j < u.length; j++)
                        u[j] = (float)(u[j] + alpha*(c > 0 ? clip(c*(u[j]-target[j])) : 4));
                }
                negative[p] += count*dt;
            }
            alpha = o.learningRate*(1-epoch/(double)epochs);
        }
    }

    private static double clip(double g) { return Math.min(4, Math.max(-4, g)); }
}
