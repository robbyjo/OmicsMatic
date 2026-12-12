/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;

/** NumPy's unweighted float64 polyfit for a line with the default rank cutoff. */
public final class NumpyPolyfit {
    private NumpyPolyfit() {}

    public record Fit(double slope, double intercept, int rank, double[] singularValues,
                      double rcond, Double residualSumSquares) {}

    public static Fit fit(double[] x, double[] y) {
        if (x == null || y == null || x.length == 0 || x.length != y.length) {
            throw new IllegalArgumentException("Supply the same positive number of x and y values");
        }
        double xSquares = 0;
        for (double value : x) {
            if (!Double.isFinite(value)) throw new IllegalArgumentException("Nonfinite x prevents the least-squares fit");
            xSquares += value * value;
        }
        double xScale = Math.sqrt(xSquares);
        if (xScale == 0) throw new IllegalArgumentException("The x column has zero scale and its SVD cannot converge");
        double unitScale = Math.sqrt(x.length);
        double[][] design = new double[x.length][2];
        for (int i = 0; i < x.length; i++) {
            design[i][0] = x[i] / xScale;
            design[i][1] = 1 / unitScale;
        }

        var svd = new SingularValueDecomposition(new Array2DRowRealMatrix(design, false));
        double[] singular = svd.getSingularValues();
        double rcond = x.length * Math.ulp(1.0);
        int rank = 0;
        while (rank < singular.length && singular[rank] > rcond * singular[0]) rank++;
        double maxResponse = 0;
        for (double value : y) {
            if (!Double.isFinite(value)) {
                Double residual = rank == 2 && x.length > 2 ? Double.valueOf(Double.NaN) : null;
                return new Fit(Double.NaN, Double.NaN, rank, singular, rcond, residual);
            }
            maxResponse = Math.max(maxResponse, Math.abs(value));
        }
        // Scale extreme right-hand sides before forming U' y, as LAPACK does for its solve.
        double responseScale = (maxResponse > 1e290 || (maxResponse > 0 && maxResponse < 1e-290))
                ? maxResponse : 1;
        double[] coefficients = new double[2];
        double[] projections = new double[rank];
        var u = svd.getU();
        var v = svd.getV();
        for (int k = 0; k < rank; k++) {
            double projection = 0;
            for (int i = 0; i < x.length; i++) projection += u.getEntry(i, k) * (y[i] / responseScale);
            projections[k] = projection;
            projection /= singular[k];
            for (int j = 0; j < 2; j++) coefficients[j] += v.getEntry(j, k) * projection;
        }
        double slope = (coefficients[0] / xScale) * responseScale;
        double intercept = (coefficients[1] / unitScale) * responseScale;
        Double residual = null;
        if (rank == 2 && x.length > 2) {
            double squares = 0;
            for (int i = 0; i < x.length; i++) {
                // Work in the scaled column space to avoid cancellation of a large slope and intercept.
                double fitted = u.getEntry(i, 0) * projections[0] + u.getEntry(i, 1) * projections[1];
                double error = (y[i] / responseScale - fitted) * responseScale;
                squares += error * error;
            }
            residual = squares;
        }
        return new Fit(slope, intercept, rank, singular, rcond, residual);
    }
}
