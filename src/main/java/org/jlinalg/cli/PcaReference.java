/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;

/** Dense reference PCA of an observations-by-features matrix. */
final class PcaReference {
    private PcaReference() {}

    /** Scores are U D, loadings are V, and totalSS includes all components. */
    record Model(double[] center, double[] scale, double[][] loadings, double[] singular,
                 double[][] scores, double totalSS) {}

    static Model fit(double[][] matrix, int k, String scaling) throws IOException {
        if (matrix == null || matrix.length < 2 || matrix[0] == null || matrix[0].length == 0)
            throw new IOException("Supply at least two reference rows and one feature");
        int n = matrix.length, p = matrix[0].length;
        if (scaling == null || !(scaling.equals("none") || scaling.equals("center")
                || scaling.equals("standard") || scaling.equals("binomial")))
            throw new IOException("Choose none, center, standard or binomial scaling");
        boolean centered = !scaling.equals("none");
        boolean binomial = scaling.equals("binomial");
        int limit = Math.min(p, centered ? n - 1 : n);
        if (k < 1 || k > limit)
            throw new IOException("Choose between 1 and " + limit + " components for these dimensions and scaling");

        double[] maxima = new double[p];
        for (int i = 0; i < n; i++) {
            if (matrix[i] == null || matrix[i].length != p)
                throw new IOException("Inconsistent reference matrix width at row " + (i+1));
            for (int j = 0; j < p; j++) {
                double x = matrix[i][j];
                if (!Double.isFinite(x))
                    throw new IOException("Nonfinite reference value at row " + (i+1) + ", column " + (j+1));
                if (binomial && (x < 0 || x > 2))
                    throw new IOException("Binomial scaling requires values in [0,2] at row " + (i+1)
                            + ", column " + (j+1));
                maxima[j] = Math.max(maxima[j], Math.abs(x));
            }
        }

        double[] center = new double[p], scale = new double[p];
        Arrays.fill(scale, 1.0);
        double[][] z = new double[n][p];
        double largest = 0;
        for (int j = 0; j < p; j++) {
            if (centered) center[j] = mean(matrix, j, maxima[j]);
            if (binomial) {
                scale[j] = Math.sqrt(center[j] * (1.0 - center[j] / 2.0));
            } else if (scaling.equals("standard")) {
                double sd = 0, divisor = Math.sqrt(n - 1.0);
                for (double[] row : matrix) sd = Math.hypot(sd, (row[j] - center[j]) / divisor);
                scale[j] = sd;
            }
            if (!(scale[j] > 0) || !Double.isFinite(scale[j]))
                throw new IOException("Zero or nonfinite scale in column " + (j+1)
                        + ". Remove the constant feature or rescale the input");
            for (int i = 0; i < n; i++) {
                double value = (matrix[i][j] - center[j]) / scale[j];
                if (!Double.isFinite(value)) throw new IOException("Rescale reference column " + (j+1));
                z[i][j] = value;
                largest = Math.max(largest, Math.abs(value));
            }
        }
        if (!(largest > 0)) throw new IOException("Reference matrix has rank zero after scaling");

        // Keep the SVD near unit scale, even for very small or very large matrices.
        for (double[] row : z) for (int j = 0; j < p; j++) row[j] /= largest;
        var svd = new SingularValueDecomposition(new Array2DRowRealMatrix(z, false));
        double[] spectrum = svd.getSingularValues();
        double norm = 0;
        for (double value : spectrum) norm = Math.hypot(norm, value);
        norm *= largest;
        double totalSS = norm * norm;
        if (!(totalSS > 0) || !Double.isFinite(totalSS))
            throw new IOException("Total sum of squares is outside the representable range. Rescale the reference");
        double tolerance = Math.max(n, p) * Math.ulp(1.0) * spectrum[0];
        if (!(spectrum[k-1] > tolerance))
            throw new IOException("Requested components exceed numerical rank. Reduce the component count");

        var u = svd.getU();
        var v = svd.getV();
        double[][] loadings = new double[p][k], scores = new double[n][k];
        double[] singular = new double[k];
        for (int c = 0; c < k; c++) {
            singular[c] = spectrum[c] * largest;
            int pivot = 0;
            for (int j = 1; j < p; j++)
                if (Math.abs(v.getEntry(j, c)) > Math.abs(v.getEntry(pivot, c))) pivot = j;
            double sign = v.getEntry(pivot, c) < 0 ? -1 : 1;
            for (int j = 0; j < p; j++) loadings[j][c] = sign * v.getEntry(j, c);
            for (int i = 0; i < n; i++) scores[i][c] = sign * u.getEntry(i, c) * singular[c];
        }
        return new Model(center, scale, loadings, singular, scores, totalSS);
    }

    /** Power-of-two scaling prevents overflow in the compensated sum. */
    private static double mean(double[][] matrix, int j, double largest) {
        int exponent = Math.getExponent(largest);
        double sum = 0, correction = 0;
        boolean constant = true;
        for (double[] row : matrix) {
            constant &= row[j] == matrix[0][j];
            double x = Math.scalb(row[j], -exponent);
            double next = sum + x;
            correction += Math.abs(sum) >= Math.abs(x) ? (sum - next) + x : (x - next) + sum;
            sum = next;
        }
        if (constant) return matrix[0][j];
        return Math.scalb((sum + correction) / matrix.length, exponent);
    }
}
