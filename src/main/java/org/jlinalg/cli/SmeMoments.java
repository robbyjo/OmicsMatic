/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import java.util.BitSet;
import jdistlib.Normal;

/** Three-component SME moment fit, with a full additive background and focal-specific interaction mask. */
final class SmeMoments {
    private final double[][] x;
    private final double[] y;
    private final Kernel additive;
    private final double[] ky;
    private final double[][] probes;
    private final double[][] kz;
    private final double[][] exactK;
    private final double traceKK;

    record Fit(double[] vc, double[] samplingVariance, double[] se, double[] pve, double[] p, String status) {
        static Fit missing(String status) {
            double[] values = {Double.NaN, Double.NaN, Double.NaN};
            return new Fit(values, values, values, values, values, status);
        }
    }

    SmeMoments(double[][] x, double[] y, double[][] probes) {
        this.x = x;
        this.y = y;
        this.probes = probes;
        BitSet all = new BitSet(x.length);
        all.set(0, x.length);
        additive = new Kernel(x, all, x.length, null);
        ky = additive.apply(y);
        if (probes == null) {
            long available = Runtime.getRuntime().maxMemory() -
                    (Runtime.getRuntime().totalMemory() - Runtime.getRuntime().freeMemory());
            if (16.0 * y.length * y.length > available)
                throw new IllegalArgumentException("Exact trace matrices exceed available heap; increase -Xmx or supply --trace-vectors");
            exactK = additive.dense();
            traceKK = inner(exactK, exactK);
            kz = null;
        } else {
            kz = new double[probes.length][];
            for (int i = 0; i < probes.length; i++) kz[i] = additive.apply(probes[i]);
            traceKK = inner(kz,kz) / probes.length;
            exactK = null;
        }
    }

    Fit fit(int focal, SmePartnerMask.Selection mask) {
        if (mask.divisor() == 0 || mask.partners().isEmpty()) return Fit.missing("NO_ACTIVE_PARTNERS");
        var interaction = new Kernel(x, mask.partners(), mask.divisor(), x[focal]);
        double[] gy = interaction.apply(y);
        double gg = 0, kg = 0, traceG = 0;
        if (probes == null) {
            double[][] g = interaction.dense();
            gg = inner(g,g);
            kg = inner(exactK,g);
            for (int i = 0; i < y.length; i++) traceG += g[i][i];
        } else {
            for (int i = 0; i < probes.length; i++) {
                double[] gz = interaction.apply(probes[i]);
                gg += dot(gz,gz);
                kg += dot(kz[i],gz);
                traceG += dot(probes[i],gz);
            }
            gg /= probes.length;
            kg /= probes.length;
            traceG /= probes.length;
        }
        // The released method fixes additive/residual cross-trace at the number of observed samples.
        double[][] moments = {{traceKK, kg, y.length}, {kg, gg, traceG}, {y.length, traceG, y.length}};
        double[][] inverse = MvMapitMoments.inverseGram(moments);
        if (inverse == null) return Fit.missing("SINGULAR_MOMENTS");
        double[] q = {dot(y,ky), dot(y,gy), dot(y,y)};
        double[] vc = new double[3];
        for (int i = 0; i < vc.length; i++) vc[i] = dot(inverse[i], q);
        double sum = vc[0] + vc[1] + vc[2];
        double[] pve = new double[3], variance = new double[3], se = new double[3], p = new double[3];
        for (int component = 0; component < 3; component++) {
            // This is the diagonal of inverse(S) cov(q) inverse(S) using the fitted signed components.
            double[] h = new double[y.length];
            for (int i = 0; i < y.length; i++)
                h[i] = inverse[component][0] * ky[i] + inverse[component][1] * gy[i] + inverse[component][2] * y[i];
            variance[component] = 2 * (vc[0] * dot(h, additive.apply(h)) +
                    vc[1] * dot(h, interaction.apply(h)) + vc[2] * dot(h, h));
            pve[component] = vc[component] / sum;
            se[component] = Math.sqrt(variance[component]);
            double z = vc[component] / se[component];
            p[component] = 1 - Normal.cumulative(z, 0, 1, true, false);
        }
        String status = "OK";
        if (variance[1] < 0) status = "NEGATIVE_INTERACTION_SAMPLING_VARIANCE";
        else if (se[1] == 0 || !Double.isFinite(p[1])) status = "UNDEFINED_OR_ZERO_INTERACTION_SE";
        else if (p[1] == 0) status = "ONE_SIDED_TAIL_ROUNDED_TO_ZERO";
        else if (Arrays.stream(variance).anyMatch(v -> v < 0)) status = "NEGATIVE_NUISANCE_SAMPLING_VARIANCE";
        return new Fit(vc, variance, se, pve, p, status);
    }

    private static double inner(double[][] a, double[][] b) {
        double sum = 0;
        for (int i = 0; i < a.length; i++) sum += dot(a[i], b[i]);
        return sum;
    }

    private static double dot(double[] a, double[] b) {
        double sum = 0;
        for (int i = 0; i < a.length; i++) sum += a[i] * b[i];
        return sum;
    }

    private record Kernel(double[][] genotype, BitSet partners, int divisor, double[] focal) {
        double[] apply(double[] v) {
            double[] input = v;
            if (focal != null) {
                input = new double[v.length];
                for (int i = 0; i < v.length; i++) input[i] = v[i] * focal[i];
            }
            double[] out = new double[v.length];
            for (int j = partners.nextSetBit(0); j >= 0; j = partners.nextSetBit(j + 1)) {
                double[] row = genotype[j];
                double projection = dot(input, row);
                for (int i = 0; i < v.length; i++) out[i] += row[i] * projection;
            }
            for (int i = 0; i < v.length; i++) out[i] = (focal == null ? out[i] : out[i] * focal[i]) / divisor;
            return out;
        }

        double[][] dense() {
            int n = genotype[0].length;
            double[][] matrix = new double[n][n];
            for (int j = partners.nextSetBit(0); j >= 0; j = partners.nextSetBit(j + 1)) {
                double[] row = genotype[j];
                for (int i = 0; i < n; i++)
                    for (int k = 0; k <= i; k++) matrix[i][k] += row[i] * row[k];
            }
            for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) {
                double val = matrix[i][j] / divisor;
                matrix[i][j] = matrix[j][i] = focal == null ? val : val * focal[i] * focal[j];
            }
            return matrix;
        }
    }
}
