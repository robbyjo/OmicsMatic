/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import org.netlib.lapack.Dgesdd;
import org.netlib.lapack.Sgesdd;
import org.netlib.util.intW;

/** Centered PCA followed by least squares on the centered batch design. */
final class ScibMetricsPcr {
    private ScibMetricsPcr() {}
    record Result(double pre, double post, double comparison) {}
    private record Svd(double[] singular, double[] left, double[] rightTranspose, double[] means) {}

    static Result compare(double[][] pre, double[][] post, String[] batch, boolean categorical,
                          Integer components, boolean scale, boolean single, List<String> warnings) {
        if (pre.length < 2 || pre.length != post.length || pre.length != batch.length)
            throw new IllegalArgumentException("PCR requires matched pre, post and batch axes with at least two cells");
        var groups = new LinkedHashMap<String,Integer>();
        for (String name : batch) groups.computeIfAbsent(name, k -> groups.size());
        double[][] design = new double[batch.length][categorical ? groups.size() : 1];
        for (int i = 0; i < batch.length; i++) {
            if (categorical) design[i][groups.get(batch[i])] = 1;
            else design[i][0] = Double.parseDouble(batch[i]);
        }
        Svd fit = centeredSvd(design, single);
        double cutoff = Math.max(design.length, design[0].length)
                * (single ? Math.ulp(1.0f) : Math.ulp(1.0)) * fit.singular[0];
        int rank = 0;
        while (rank < fit.singular.length && fit.singular[rank] >= cutoff && fit.singular[rank] > 0) rank++;
        double a = explained(pre, design, fit, rank, components, single);
        double b = explained(post, design, fit, rank, components, single);
        if (scale && a == 0) throw new IllegalArgumentException("Pre-integration PCR is zero. Scaled PCR divides by zero. Use --scale false for the signed difference");
        double result = scale ? (a - b) / a : b - a;
        if (scale && result < 0) {
            warnings.add("PCR comparison score is negative because batch variance contribution increased after integration. The 0.3.3 scaled result is set to 0.");
            result = 0;
        }
        if (Double.isNaN(result))
            warnings.add("PCR is undefined for these coordinates or this covariate. Check constant inputs and zero-variance principal components.");
        return new Result(a, b, result);
    }

    private static double explained(double[][] x, double[][] rawDesign, Svd design, int rank, Integer components, boolean single) {
        Svd pcs = centeredSvd(x, single);
        int count = components == null ? pcs.singular.length : components;
        if (count < 1 || count > pcs.singular.length) throw new IllegalArgumentException("Choose --n-components between 1 and min(cells, dimensions) for both embeddings");
        if (rank == 0) return Double.NaN;
        double weighted = 0, total = 0;
        int n = x.length;
        double[] pc = new double[n], coefficients = new double[design.means.length];
        double[] residuals = new double[n], squaredDeviations = new double[n];
        for (int k = 0; k < count; k++) {
            double mean = 0;
            for (int i = 0; i < n; i++) {
                pc[i] = cast(pcs.left[k * n + i] * pcs.singular[k], single);
                mean += pc[i];
            }
            mean /= n;
            Arrays.fill(coefficients, 0);
            for (int d = 0; d < rank; d++) {
                int start = d * n;
                double dot = 0;
                for (int i = 0; i < n; i++) dot += design.left[start + i] * pc[i];
                double factor = cast(cast(dot, single) * cast(1 / design.singular[d], single), single);
                for (int j = 0; j < coefficients.length; j++)
                    coefficients[j] += design.rightTranspose[d + j * design.singular.length] * factor;
            }
            for (int i = 0; i < n; i++) {
                double fitted = 0;
                for (int j = 0; j < coefficients.length; j++) {
                    double centered = cast(cast(rawDesign[i][j],single) - design.means[j],single);
                    fitted += centered * cast(coefficients[j],single);
                }
                double error = cast(pc[i] - cast(fitted,single),single);
                residuals[i] = cast(error * error,single);
                double deviation = cast(pc[i] - cast(mean,single),single);
                squaredDeviations[i] = cast(deviation * deviation,single);
            }
            double residual = sum(residuals,0,n,single);
            double ss = sum(squaredDeviations,0,n,single);
            // JAX lstsq returns the squared, dtype-rounded Euclidean norm.
            // The intermediate rounding matters when batch contribution is close to zero.
            double norm = cast(Math.sqrt(cast(residual, single)), single);
            double r2 = Math.max(0, 1 - cast(cast(norm * norm, single) / cast(ss, single), single));
            double variance = cast(pcs.singular[k] * pcs.singular[k] / (n - 1), single);
            weighted += r2 * variance;
            total += variance;
        }
        return cast(weighted / total, single);
    }

    // Keep intermediate reductions in the requested dtype.
    private static double sum(double[] values, int start, int end, boolean single) {
        if (end - start == 1) return values[start];
        int middle = start + (end - start) / 2;
        return cast(sum(values,start,middle,single) + sum(values,middle,end,single), single);
    }

    private static double cast(double value, boolean single) { return single ? (float)value : value; }

    private static Svd centeredSvd(double[][] x, boolean single) {
        int n = x.length, p = x[0].length, k = Math.min(n, p);
        int size = Math.multiplyExact(n, p), nu = Math.multiplyExact(n, k), nv = Math.multiplyExact(k, p);
        double[] means = new double[p];
        for (double[] row : x) {
            if (row.length != p || p == 0) throw new IllegalArgumentException("Supply a rectangular coordinate matrix");
            for (int j = 0; j < p; j++) {
                double value = cast(row[j], single);
                if (!Double.isFinite(value)) throw new IllegalArgumentException("PCR requires finite coordinates and covariates");
                means[j] += value;
            }
        }
        for (int j = 0; j < p; j++) means[j] = cast(means[j] / n, single);
        int[] integers = new int[Math.multiplyExact(8, k)];
        var info = new intW(0);
        double[] s = new double[k], u = new double[nu], right = new double[nv];
        if (single) {
            float[] a = new float[size], sv = new float[k], left = new float[nu], vt = new float[nv], query = new float[1];
            for (int j = 0; j < p; j++) for (int i = 0; i < n; i++) a[j*n+i] = (float)x[i][j] - (float)means[j];
            Sgesdd.sgesdd("S",n,p,a,0,n,sv,0,left,0,n,vt,0,k,query,0,-1,integers,0,info);
            check(info);
            int lwork = (int)Math.ceil(query[0]);
            Sgesdd.sgesdd("S",n,p,a,0,n,sv,0,left,0,n,vt,0,k,new float[lwork],0,lwork,integers,0,info);
            for (int i = 0; i < k; i++) s[i] = sv[i];
            for (int i = 0; i < nu; i++) u[i] = left[i];
            for (int i = 0; i < nv; i++) right[i] = vt[i];
        } else {
            double[] a = new double[size], vt = right, query = new double[1];
            for (int j = 0; j < p; j++) for (int i = 0; i < n; i++) a[j*n+i] = x[i][j] - means[j];
            Dgesdd.dgesdd("S",n,p,a,0,n,s,0,u,0,n,vt,0,k,query,0,-1,integers,0,info);
            check(info);
            int lwork = (int)Math.ceil(query[0]);
            Dgesdd.dgesdd("S",n,p,a,0,n,s,0,u,0,n,vt,0,k,new double[lwork],0,lwork,integers,0,info);
        }
        check(info);
        return new Svd(s,u,right,means);
    }

    private static void check(intW info) {
        if (info.val != 0) throw new IllegalArgumentException("LAPACK gesdd failed with info " + info.val + ". Check input dimensions and precision");
    }
}
