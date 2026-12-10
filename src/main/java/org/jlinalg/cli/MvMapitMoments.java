/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import jdistlib.Normal;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.LUDecomposition;

/** One-trait MAPIT moment estimates using all nonconstant variants as background. */
final class MvMapitMoments {
    private static final double NA = Double.NaN;
    private final double[][] standardized;
    private final double[][] gram;
    private final double[] phenotype;
    private final List<double[]> nuisance = new ArrayList<>();
    private final int variableCount;

    record Result(double interaction, double background, double residual, double pve,
                  double variance, double se, double z, double normalP, double p,
                  String method, String status) {
        static Result unavailable(String method, String reason) {
            return new Result(NA, NA, NA, NA, NA, NA, NA, NA, NA, method, reason);
        }
    }

    MvMapitMoments(MvMapitData data, boolean eigenTest) {
        phenotype = data.phenotype();
        int n = phenotype.length;
        if (n == 0 || Arrays.stream(phenotype).allMatch(value -> value == phenotype[0]))
            throw new IllegalArgumentException("A varying phenotype is required; a constant trait cannot identify an epistatic variance component");
        if (n < data.covariates().length + 4)
            throw new IllegalArgumentException("Provide at least four samples plus one per covariate to distinguish three kernel components");
        long available = Runtime.getRuntime().maxMemory() -
                (Runtime.getRuntime().totalMemory() - Runtime.getRuntime().freeMemory());
        double additional = 8.0 * n * n * (eigenTest ? 18 : 5) + 8.0 * n * data.genotypes().length;
        if (additional > available)
            throw new IllegalArgumentException("Dense sample kernels exceed available Java heap; increase -Xmx or use a defined smaller sample cohort");
        double[] intercept = new double[n];
        Arrays.fill(intercept, 1);
        addBasis(nuisance, intercept);
        for (int j = 0; j < data.covariates().length; j++) {
            if (!addBasis(nuisance, shifted(data.covariates()[j])))
                throw new IllegalArgumentException("Collinear covariate " + data.covariateNames().get(j) + "; remove redundant covariates");
        }
        standardized = new double[data.genotypes().length][];
        gram = new double[n][n];
        int count = 0;
        for (int j = 0; j < standardized.length; j++) {
            double[] x = standardize(data.genotypes()[j]);
            if (x == null) continue;
            standardized[j] = x;
            count++;
            for (int a = 0; a < n; a++) {
                for (int b = 0; b <= a; b++) gram[a][b] += x[a] * x[b];
            }
        }
        if (count < 2)
            throw new IllegalArgumentException("Provide two or more nonconstant variants to construct a leave-one-out background kernel");
        variableCount = count;
    }

    int variableCount() { return variableCount; }
    boolean variable(int i) { return standardized[i] != null; }

    Result fit(int index, String test, double threshold, double accuracy) {
        final double[] x = standardized[index];
        if (x == null) return Result.unavailable(test, "CONSTANT_VARIANT");
        var basis = new ArrayList<>(nuisance);
        if (!addBasis(basis, x)) return Result.unavailable(test, "FOCAL_COLLINEAR_WITH_COVARIATES");
        int n = x.length;
        double[][] g = new double[n][n];
        double[][] k = new double[n][n];
        double[][] m = new double[n][n];
        double rawKNorm2 = 0;
        double rawGNorm2 = 0;
        for (int a = 0; a < n; a++) {
            m[a][a] = 1;
            for (int b = 0; b <= a; b++) {
                double background = (gram[a][b] - x[a] * x[b]) / (variableCount - 1);
                k[a][b] = k[b][a] = background;
                g[a][b] = g[b][a] = background * x[a] * x[b];
                int multiplicity = a == b ? 1 : 2;
                rawKNorm2 += multiplicity * background * background;
                rawGNorm2 += multiplicity * g[a][b] * g[a][b];
            }
        }
        // Successive orthogonal rank-one projections implement M A M without dense matrix products.
        double[] y = shifted(phenotype);
        double centeredScale = norm(y);
        for (double[] unit : basis) {
            projectBoth(g, unit);
            projectBoth(k, unit);
            subtract(y, unit, dot(unit, y));
            for (int a = 0; a < n; a++) {
                for (int b = 0; b <= a; b++) {
                    m[a][b] -= unit[a] * unit[b];
                    m[b][a] = m[a][b];
                }
            }
        }
        if (norm(y) <= basisTolerance(n) * centeredScale) Arrays.fill(y, 0);
        double[][][] components = {g, k, m};
        double[][] moments = new double[3][3];
        double[][] applied = new double[3][];
        double[] q = new double[3];
        for (int a = 0; a < 3; a++) {
            applied[a] = multiply(components[a], y);
            q[a] = dot(y, applied[a]);
            for (int b = 0; b <= a; b++) {
                double total = 0;
                for (int i = 0; i < n; i++) total += dot(components[a][i], components[b][i]);
                moments[a][b] = moments[b][a] = total;
            }
        }
        double eps = basisTolerance(n);
        if (moments[0][0] <= rawGNorm2 * eps * eps || moments[1][1] <= rawKNorm2 * eps * eps)
            return Result.unavailable(test, "SINGULAR_KERNEL_MOMENTS");
        double[][] inverse = inverseGram(moments);
        if (inverse == null) return Result.unavailable(test, "SINGULAR_KERNEL_MOMENTS");
        double[] delta = multiply(inverse, q);
        double pve = delta[0] / (delta[0] + delta[1] + delta[2]);
        double[] hy = new double[n];
        for (int a = 0; a < 3; a++) subtract(hy, applied[a], -inverse[0][a]);
        double variance = 0;
        for (int a = 0; a < 3; a++)
            variance += 2 * delta[a] * dot(hy, multiply(components[a], hy));
        double se = Math.sqrt(variance);
        double z = delta[0] / se;
        double normalP = 2 * Normal.cumulative(Math.abs(z), 0, 1, false, false);
        String method = "normal";
        String status = "OK";
        double p = normalP;
        if (test.equals("davies") || (test.equals("hybrid") && normalP <= threshold)) {
            var tail = MvMapitMixture.test(delta[0], components, moments, inverse[0], q, accuracy);
            method = tail.method();
            status = tail.status();
            p = tail.p();
        } else if (!Double.isFinite(normalP)) {
            status = variance < 0 ? "NEGATIVE_NORMAL_VARIANCE" : "UNDEFINED_NORMAL_TEST";
        } else if (se == 0) {
            status = "ZERO_STANDARD_ERROR";
        }
        return new Result(delta[0], delta[1], delta[2], pve, variance, se, z, normalP, p, method, status);
    }

    private static double[] shifted(double[] values) {
        double[] centered = values.clone();
        for (int i = 0; i < values.length; i++) centered[i] -= values[0];
        return centered;
    }

    private static double[] standardize(double[] raw) {
        boolean constant = true;
        double mean = 0;
        for (int i = 0; i < raw.length; i++) {
            if (raw[i] != raw[0]) constant = false;
            mean += raw[i] / raw.length;
        }
        if (constant) return null;
        double[] centered = raw.clone();
        for (int i = 0; i < raw.length; i++) centered[i] -= mean;
        double sd = norm(centered) / Math.sqrt(raw.length - 1);
        if (!(sd > 0) || !Double.isFinite(sd))
            throw new IllegalArgumentException("Genotype sample SD is outside the numeric range; check genotype units");
        for (int i = 0; i < raw.length; i++) centered[i] /= sd;
        return centered;
    }

    private static boolean addBasis(List<double[]> basis, double[] values) {
        double[] v = values.clone();
        double original = norm(v);
        if (!(original > 0) || !Double.isFinite(original)) return false;
        for (int pass = 0; pass < 2; pass++)
            for (double[] u : basis) subtract(v, u, dot(u, v));
        double length = norm(v);
        if (length <= basisTolerance(values.length) * original) return false;
        for (int i = 0; i < v.length; i++) v[i] /= length;
        basis.add(v);
        return true;
    }

    private static double basisTolerance(int n) { return 64 * Math.ulp(1.0) * Math.sqrt(n); }

    private static void projectBoth(double[][] a, double[] u) {
        double[] au = multiply(a, u);
        double uau = dot(au, u);
        for (int i = 0; i < u.length; i++) {
            for (int j = 0; j <= i; j++) {
                double value = a[i][j] - au[i] * u[j] - u[i] * au[j] + uau * u[i] * u[j];
                a[i][j] = a[j][i] = value;
            }
        }
    }

    /** Scale the moment Gram matrix before checking numerical rank. */
    static double[][] inverseGram(double[][] s) {
        int size = s.length;
        double[] scales = new double[size];
        double[][] scaled = new double[size][size];
        for (int i = 0; i < size; i++) {
            scales[i] = Math.sqrt(s[i][i]);
            if (!(scales[i] > 0) || !Double.isFinite(scales[i])) return null;
        }
        for (int i = 0; i < size; i++) for (int j = 0; j < size; j++)
            scaled[i][j] = s[i][j] / scales[i] / scales[j];
        var solver = new LUDecomposition(new Array2DRowRealMatrix(scaled, false), 64 * Math.ulp(1.0)).getSolver();
        if (!solver.isNonSingular()) return null;
        double[][] inverse = solver.getInverse().getData();
        for (int i = 0; i < size; i++) for (int j = 0; j < size; j++)
            inverse[i][j] = inverse[i][j] / scales[i] / scales[j];
        return inverse;
    }

    static double[] multiply(double[][] matrix, double[] v) {
        double[] result = new double[matrix.length];
        for (int i = 0; i < matrix.length; i++) result[i] = dot(matrix[i], v);
        return result;
    }

    private static double dot(double[] a, double[] b) {
        double total = 0;
        for (int i = 0; i < a.length; i++) total += a[i] * b[i];
        return total;
    }

    private static double norm(double[] v) {
        double norm = 0;
        for (double value : v) norm = Math.hypot(norm, value);
        return norm;
    }

    private static void subtract(double[] target, double[] unit, double scale) {
        for (int i = 0; i < target.length; i++) target[i] -= scale * unit[i];
    }
}
