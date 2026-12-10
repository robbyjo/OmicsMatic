/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;

/** Moment and analytic sampling-variance equations in the P242 FAME executable, cfdd03f. */
final class FameMoments {
    record Fit(double[] vc, double[] se, double[] samplingVariance, int[] sizes, String status) {}

    private final double[][] x;
    private final int[] annotations;
    private final int gxgBin;
    private final int focal;
    private final double focalMeanOverSd;
    private final int additiveBins;
    private final int[] sizes;

    FameMoments(double[][] x, int[] annotations, int additiveBins, int gxgBin,
                int focal, double focalMeanOverSd) {
        this.x = x;
        this.annotations = annotations;
        this.gxgBin = gxgBin;
        this.focal = focal;
        this.focalMeanOverSd = focalMeanOverSd;
        this.additiveBins = additiveBins;
        sizes = new int[additiveBins + 1];
        for (int bin : annotations) sizes[bin]++;
        sizes[additiveBins] = sizes[gxgBin] - (annotations[focal] == gxgBin ? 1 : 0);
        for (int size : sizes) if (size == 0)
            throw new IllegalArgumentException("Empty additive or interaction component; provide populated bins and at least one remaining interaction partner");
    }

    Fit fit(double[] y, double[][] probes) {
        int kernels = sizes.length;
        int noise = kernels;
        int components = kernels + 1;
        double[][] moments = new double[components][components];
        int draws = probes == null ? y.length : probes.length;
        double multiplier = probes == null ? 1 : 1.0 / draws;
        double[] basis = probes == null ? new double[y.length] : null;
        for (int b = 0; b < draws; b++) {
            if (probes == null) basis[b] = 1;
            double[] z = probes == null ? basis : probes[b];
            double[][] projected = apply(z, null);
            for (int i = 0; i < kernels; i++) {
                for (int j = i; j < kernels; j++)
                    moments[i][j] += multiplier * dot(projected[i], projected[j]);
            }
            moments[additiveBins][noise] += multiplier * dot(projected[additiveBins], z);
            if (probes == null) basis[b] = 0;
        }
        for (int i = 0; i < additiveBins; i++) moments[i][noise] = y.length;
        moments[noise][noise] = y.length;
        for (int i = 0; i < components; i++)
            for (int j = i+1; j < components; j++) moments[j][i] = moments[i][j];
        double[][] inverse = MvMapitMoments.inverseGram(moments);
        if (inverse == null) {
            double[] na = new double[components];
            Arrays.fill(na, Double.NaN);
            return new Fit(na, na, na, sizes, "SINGULAR_MOMENT_EQUATIONS");
        }
        double[] rhs = new double[components];
        double[][] ky = apply(y, rhs);
        rhs[noise] = dot(y, y);
        double[] estimate = MvMapitMoments.multiply(inverse, rhs);
        double[] variance = new double[components];
        double[] se = new double[components];
        String status = "OK";
        for (int c = 0; c < components; c++) {
            double[] h = new double[y.length];
            for (int k = 0; k < components; k++)
                add(h, k == noise ? y : ky[k], inverse[c][k]);
            double[][] kh = apply(h, null);
            double value = estimate[noise] * dot(h, h);
            for (int k = 0; k < kernels; k++) value += estimate[k] * dot(h, kh[k]);
            variance[c] = 2 * value;
            se[c] = Math.sqrt(variance[c]);
            if (!Double.isFinite(estimate[c]) || !Double.isFinite(se[c]))
                status = variance[c] < 0 ? "NEGATIVE_SAMPLING_VARIANCE" : "NONFINITE_FIT";
        }
        return new Fit(estimate, se, variance, sizes, status);
    }

    /** The archived code clears the focal raw dot product before centering; its left and right
     * interaction vectors differ for that term. The RHS accumulates the squared right projection. */
    private double[][] apply(double[] v, double[] quadratic) {
        double[][] output = new double[sizes.length][v.length];
        double[] target = x[focal];
        for (int j = 0; j < x.length; j++) {
            double[] genotype = x[j];
            int bin = annotations[j];
            double projection = dot(genotype, v);
            add(output[bin], genotype, projection / sizes[bin]);
            if (quadratic != null) quadratic[bin] += projection * projection / sizes[bin];
            if (bin != gxgBin) continue;
            double epistasis = 0;
            for (int i = 0; i < v.length; i++) {
                double right = (j == focal ? -focalMeanOverSd : genotype[i]) * target[i];
                epistasis += right * v[i];
            }
            double weight = epistasis / sizes[additiveBins];
            for (int i = 0; i < v.length; i++)
                output[additiveBins][i] += weight * genotype[i] * target[i];
            if (quadratic != null)
                quadratic[additiveBins] += epistasis * epistasis / sizes[additiveBins];
        }
        return output;
    }

    private static void add(double[] sum, double[] row, double weight) {
        for (int i = 0; i < sum.length; i++) sum[i] += weight * row[i];
    }

    private static double dot(double[] a, double[] b) {
        double sum = 0;
        for (int i = 0; i < a.length; i++) sum += a[i] * b[i];
        return sum;
    }
}
