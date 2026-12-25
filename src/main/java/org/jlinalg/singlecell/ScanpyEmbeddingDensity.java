/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.math.BigDecimal;
import java.util.*;

/** Scanpy tl.embedding_density at the input cells, with separate bivariate KDEs per category. */
public final class ScanpyEmbeddingDensity {
    private ScanpyEmbeddingDensity() {}

    public enum Profile { SCANPY_1_10_4, SCANPY_1_13_0 }
    public enum Status { OK, TOO_FEW, SINGULAR, CONSTANT, UNSTABLE_RANGE, ILL_CONDITIONED }
    public record Group(int code, int size, Status status, double factor, double minimum, double maximum) {}
    public record Result(double[] density, double[] raw, List<Group> groups, int unassigned) {}

    /** Estimate one KDE using all observations. */
    public static Result compute(double[] x, double[] y, Profile profile) {
        return compute(x, y, new int[x.length], 1, profile);
    }

    /**
     * Codes 0 to categories-1 name independent populations. Include unused levels in
     * categories. A missing code (-1) keeps Scanpy's initialized density of zero,
     * with NaN for its unevaluated raw KDE. Outputs preserve observation order.
     * Cost is quadratic in each group size, with linear working storage.
     */
    public static Result compute(double[] x, double[] y, int[] codes, int categories, Profile profile) {
        Objects.requireNonNull(profile);
        int n = x.length;
        if (n == 0 || y.length != n || codes.length != n || categories < 0)
            throw new IllegalArgumentException("Supply paired nonempty coordinates and one code per observation");
        int[] sizes = new int[categories];
        int missing = 0;
        for (int i=0; i<n; i++) {
            int code = codes[i];
            if (code == -1) { missing++; continue; }
            if (code < 0 || code >= categories)
                throw new IllegalArgumentException("Invalid category code at row " + (i+1));
            if (!Double.isFinite(x[i]) || !Double.isFinite(y[i]))
                throw new IllegalArgumentException("Nonfinite selected coordinates at row " + (i+1));
            sizes[code]++;
        }
        int[][] rows = new int[categories][];
        for (int g=0; g<categories; g++) rows[g] = new int[sizes[g]];
        Arrays.fill(sizes, 0);
        for (int i=0; i<n; i++) if (codes[i] >= 0) rows[codes[i]][sizes[codes[i]]++] = i;
        double[] raw = new double[n], scaled = new double[n];
        Arrays.fill(raw, Double.NaN);
        List<Group> groups = new ArrayList<>();
        for (int g=0; g<rows.length; g++) {
            var group = fit(g, rows[g], x, y, raw, scaled);
            if (group.status == Status.TOO_FEW || group.status == Status.SINGULAR) {
                if (profile == Profile.SCANPY_1_10_4)
                    throw new IllegalArgumentException("Scanpy 1.10.4 cannot estimate category " + g
                            + " (" + group.status + "). Check group sizes and coordinate rank");
                for (int i : rows[g]) scaled[i] = Double.NaN;
            }
            groups.add(group);
        }
        return new Result(scaled, raw, List.copyOf(groups), missing);
    }

    // Test a line exactly on the input doubles. LAPACK can accept rank-one data
    // when the last pivot is positive only through rounding. On ordinary data
    // this exits after the first non-collinear triple.
    private static boolean onLine(int[] rows, double[] x, double[] y) {
        int i = rows[0], next = 1;
        while (next < rows.length && x[rows[next]] == x[i] && y[rows[next]] == y[i]) next++;
        if (next == rows.length) return true;
        int j = rows[next];
        if (x[i] == x[j] || y[i] == y[j]) {
            double[] axis = x[i] == x[j] ? x : y;
            for (int r : rows) if (axis[r] != axis[i]) return false;
            return true;
        }
        var x0 = new BigDecimal(x[i]);
        var y0 = new BigDecimal(y[i]);
        var dx = new BigDecimal(x[j]).subtract(x0);
        var dy = new BigDecimal(y[j]).subtract(y0);
        for (int k=next+1; k<rows.length; k++) {
            int r = rows[k];
            var left = new BigDecimal(x[r]).subtract(x0).multiply(dy);
            var right = new BigDecimal(y[r]).subtract(y0).multiply(dx);
            if (left.compareTo(right) != 0) return false;
        }
        return true;
    }

    private static Group fit(int code, int[] rows, double[] x, double[] y, double[] raw, double[] scaled) {
        int n = rows.length;
        double nan = Double.NaN;
        if (n < 3) return new Group(code,n,Status.TOO_FEW,nan,nan,nan);

        // scipy.stats.gaussian_kde uses equal weights, an unbiased covariance and Scott's rule.
        double weight = 1.0 / n;
        double factor = Math.pow(n, -1.0/6);
        if (onLine(rows,x,y)) return new Group(code,n,Status.SINGULAR,factor,nan,nan);
        var sx = new Sum();
        var sy = new Sum();
        for (int i : rows) {
            sx.add(x[i]*weight);
            sy.add(y[i]*weight);
        }
        var xx = new Sum();
        var xy = new Sum();
        var yy = new Sum();
        for (int i : rows) {
            double dx = x[i]-sx.value, dy = y[i]-sy.value;
            xx.add(dx*(dx*weight));
            xy.add(dy*(dx*weight));
            yy.add(dy*(dy*weight));
        }
        double correction = 1.0/(1.0-weight);
        double a = xx.value*correction, b = xy.value*correction, c = yy.value*correction;
        if (!Double.isFinite(a) || !Double.isFinite(b) || !Double.isFinite(c))
            throw new IllegalArgumentException("Covariance overflow in category " + code);
        double l00 = Math.sqrt(a), l10 = b/l00;
        double residual = c-l10*l10;
        if (!(l00 > 0) || !(residual > 0)) return new Group(code,n,Status.SINGULAR,factor,nan,nan);
        double l11 = Math.sqrt(residual)*factor;
        l00 *= factor;
        l10 *= factor;
        double norm = (1.0/(2*Math.PI))/l00/l11;
        if (!(norm > 0) || !Double.isFinite(norm))
            throw new IllegalArgumentException("Unrepresentable kernel normalization in category " + code);

        // Whiten via a triangular solve, without constructing an inverse or a pairwise matrix.
        double[] u = new double[n], v = new double[n], z = new double[n];
        for (int i=0; i<n; i++) {
            u[i] = x[rows[i]] / l00;
            v[i] = (y[rows[i]]-l10*u[i]) / l11;
            if (!Double.isFinite(u[i]) || !Double.isFinite(v[i]))
                throw new IllegalArgumentException("Coordinate overflow in category " + code);
        }
        double min = Double.POSITIVE_INFINITY, max = 0;
        for (int i=0; i<n; i++) {
            if (Thread.currentThread().isInterrupted()) throw new IllegalStateException("Density calculation interrupted");
            // Entries from earlier rows are already present. Include self once, then later
            // rows in observation order. Each unordered pair requires just one exponential.
            double total = z[i] + norm*weight;
            for (int j=i+1; j<n; j++) {
                double dx = u[i]-u[j], dy = v[i]-v[j];
                double term = (Math.exp(-0.5*(dx*dx+dy*dy))*norm)*weight;
                total += term;
                z[j] += term;
            }
            raw[rows[i]] = total;
            min = Math.min(min,total);
            max = Math.max(max,total);
        }
        if (!Double.isFinite(max)) throw new IllegalArgumentException("Density overflow in category " + code);
        double span = max-min;
        // Keep the actual rescaling even for nearly tied values. Surface roundoff-sensitive
        // groups explicitly. The original zero-range operation has a NaN result.
        for (int i : rows) scaled[i] = span == 0 ? nan : (raw[i]-min)/span;
        Status status = span == 0 ? Status.CONSTANT
                : span <= 64*Math.ulp(max) ? Status.UNSTABLE_RANGE
                : residual <= 64*Math.ulp(c) ? Status.ILL_CONDITIONED : Status.OK;
        return new Group(code,n,status,factor,min,max);
    }

    private static final class Sum {
        double value, correction;
        void add(double a) {
            double adjusted = a-correction;
            double next = value+adjusted;
            correction = (next-value)-adjusted;
            value = next;
        }
    }
}
