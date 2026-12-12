/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.util.Arrays;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;

/** Double-precision full-SVD PCA for dense, finite sample-by-feature data. */
public final class SklearnPca {
    private SklearnPca() {}

    public enum Orientation { SAMPLE, FEATURE }

    /** Scores and loadings have one column per retained principal component. */
    public record Fit(double[] means, double[][] scores, double[][] loadings, double[] singularValues,
                      double[] explainedVariance, double[] explainedVarianceRatio, double noiseVariance,
                      boolean zeroTotalVariance, boolean nonUniqueAxes, boolean ambiguousSign) {}

    /** Select components through the first cumulative ratio strictly above the target, then apply the cap. */
    public static Fit fit(double[][] data, Integer cap, Double target, Orientation orientation) {
        if (data == null || data.length < 1 || data[0] == null || data[0].length == 0) {
            throw new IllegalArgumentException("Provide at least one sample and one feature");
        }
        int samples = data.length;
        int features = data[0].length;
        int available = Math.min(samples, features);
        if (cap != null && (cap < 0 || cap > available)) {
            throw new IllegalArgumentException("Choose a component count from 0 to " + available);
        }
        if (target != null && !(target > 0 && target < 1)) {
            throw new IllegalArgumentException("Choose a variance target strictly between 0 and 1");
        }
        if (orientation == null) throw new IllegalArgumentException("Specify a component sign convention");

        double[] means = new double[features];
        for (double[] row : data) {
            if (row == null || row.length != features) throw new IllegalArgumentException("Matrix rows differ in length");
            for (int j = 0; j < features; j++) {
                if (!Double.isFinite(row[j])) throw new IllegalArgumentException("Supply finite PCA input values");
                means[j] += row[j];
            }
        }
        for (int j = 0; j < features; j++) means[j] /= samples;
        double[][] centered = new double[samples][features];
        for (int i = 0; i < samples; i++) {
            for (int j = 0; j < features; j++) {
                centered[i][j] = data[i][j] - means[j];
                if (!Double.isFinite(centered[i][j])) throw new IllegalArgumentException("Centering overflowed. Rescale the input values");
            }
        }
        var svd = new SingularValueDecomposition(new Array2DRowRealMatrix(centered, false));
        double[] singular = svd.getSingularValues();
        double[] variances = new double[available];
        double total = 0;
        for (int pc = 0; pc < available; pc++) {
            variances[pc] = singular[pc] * singular[pc] / (samples - 1);
            total += variances[pc];
        }
        if (samples > 1 && !Double.isFinite(total)) throw new IllegalArgumentException("Variance overflowed. Rescale the input values");
        double[] fractions = new double[available];
        for (int pc = 0; pc < available; pc++) fractions[pc] = variances[pc] / total;
        int count = cap == null ? available : cap;
        if (target != null && count > 0) {
            double cumulative = 0;
            int retained = 0;
            do {
                cumulative += fractions[retained++];
            } while (retained < count && cumulative <= target);
            count = retained;
        }

        RealMatrix u = svd.getU();
        RealMatrix v = svd.getV();
        RealMatrix orientationBasis = orientation == Orientation.SAMPLE ? u : v;
        double[][] scores = new double[samples][count];
        double[][] loadings = new double[features][count];
        double tolerance = Math.max(samples, features) * Math.ulp(1.0) * singular[0];
        boolean nonUnique = false;
        boolean ambiguousSign = false;
        for (int pc = 0; pc < count; pc++) {
            double pivot = orientationBasis.getEntry(0, pc);
            for (int i = 1; i < orientationBasis.getRowDimension(); i++) {
                double value = orientationBasis.getEntry(i, pc);
                if (Math.abs(value) > Math.abs(pivot)) pivot = value;
            }
            // Nearly tied magnitudes with opposite signs can choose different pivots in another SVD backend.
            double signTolerance = 16 * Math.ulp(Math.abs(pivot));
            for (int i = 0; i < orientationBasis.getRowDimension(); i++) {
                double value = orientationBasis.getEntry(i, pc);
                if (Math.copySign(1, value) != Math.copySign(1, pivot)
                        && Math.abs(pivot) - Math.abs(value) <= signTolerance) ambiguousSign = true;
            }
            double sign = pivot < 0 ? -1 : 1;
            for (int i = 0; i < samples; i++) scores[i][pc] = sign * u.getEntry(i, pc) * singular[pc];
            for (int j = 0; j < features; j++) loadings[j][pc] = sign * v.getEntry(j, pc);
            if (singular[pc] <= tolerance || (pc + 1 < available && singular[pc] - singular[pc + 1] <= tolerance)) {
                nonUnique = true;
            }
        }
        double remainder = 0;
        for (int pc = count; pc < available; pc++) remainder += variances[pc];
        double noiseVariance = count == available ? 0 : remainder / (available - count);
        return new Fit(means, scores, loadings, Arrays.copyOf(singular, count), Arrays.copyOf(variances, count),
                Arrays.copyOf(fractions, count), noiseVariance, total == 0, nonUnique, ambiguousSign);
    }
}
