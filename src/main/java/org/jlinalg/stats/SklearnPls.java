/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.RealMatrix;
import org.apache.commons.math3.linear.SingularValueDecomposition;

/** Dense, double-precision PLS regression using NIPALS mode A and regression deflation. */
public final class SklearnPls {
    private static final double EPS = Math.ulp(1.0);

    private SklearnPls() {}

    /** Component matrices are observations, features, or targets by component; coefficients are target by feature. */
    public record Fit(double[][] xScores, double[][] yScores, double[][] xWeights, double[][] yWeights,
                      double[][] xLoadings, double[][] yLoadings, double[][] xRotations, double[][] yRotations,
                      double[][] coefficients, double[] xMean, double[] yMean, double[] xStd, double[] yStd,
                      double[] vip, int[] iterations, List<String> warnings, String version) {

        public double[][] transformX(double[][] data) {
            return transform(data, xMean, xStd, xRotations);
        }

        public double[][] transformY(double[][] data) {
            return transform(data, yMean, yStd, yRotations);
        }

        public double[][] predict(double[][] data) {
            checkMatrix(data, xMean.length, "predictor");
            boolean standardizedCoefficients = !version.equals("1.7.1");
            double[][] predictions = new double[data.length][yMean.length];
            for (int i = 0; i < data.length; i++) {
                for (int target = 0; target < yMean.length; target++) {
                    double value = 0;
                    for (int j = 0; j < xMean.length; j++) {
                        double centered = data[i][j] - xMean[j];
                        if (standardizedCoefficients) centered /= xStd[j];
                        value += centered * coefficients[target][j];
                    }
                    predictions[i][target] = finite(value + yMean[target], "prediction");
                }
            }
            return predictions;
        }
    }

    /** Fit one or several numeric responses. Input arrays stay available for prediction in their original units. */
    public static Fit fit(double[][] x, double[][] y, int components, boolean scale,
                          int maxIterations, double tolerance, String version) {
        if (!"1.3.0".equals(version) && !"1.3.2".equals(version) && !"1.7.1".equals(version))
            throw new IllegalArgumentException("Choose PLS reference version 1.3.0, 1.3.2 or 1.7.1");
        int p = checkMatrix(x, -1, "predictor");
        int q = checkMatrix(y, -1, "response");
        int n = x.length;
        if (n < 2 || y.length != n)
            throw new IllegalArgumentException("Supply at least two observations and equal predictor and response row counts");
        int bound = !version.equals("1.7.1") ? p : Math.min(n, p);
        if (components < 1 || components > bound)
            throw new IllegalArgumentException("For reference " + version + ", choose 1 through " + bound + " components");
        if (maxIterations < 1 || !(tolerance >= 0) || !Double.isFinite(tolerance))
            throw new IllegalArgumentException("Supply a positive iteration limit and a finite nonnegative tolerance");

        double[] xMean = new double[p], yMean = new double[q], xStd = new double[p], yStd = new double[q];
        Array2DRowRealMatrix xr = center(x, scale, xMean, xStd);
        Array2DRowRealMatrix yr = center(y, scale, yMean, yStd);
        RealMatrix xWeights = new Array2DRowRealMatrix(p, components);
        RealMatrix yWeights = new Array2DRowRealMatrix(q, components);
        RealMatrix xLoadings = new Array2DRowRealMatrix(p, components);
        RealMatrix yLoadings = new Array2DRowRealMatrix(q, components);
        RealMatrix xScores = new Array2DRowRealMatrix(n, components);
        RealMatrix yScores = new Array2DRowRealMatrix(n, components);
        int[] iterations = new int[components];
        var warnings = new ArrayList<String>();

        int extracted = 0;
        for (; extracted < components; extracted++) {
            double[] seed = firstResponse(yr);
            if (seed == null) {
                warnings.add("Response residual is constant at component " + (extracted + 1)
                        + ". The remaining component columns contain zeros.");
                break;
            }
            Weights weights = extract(xr, yr, seed, tolerance, maxIterations);
            iterations[extracted] = weights.iterations();
            if (weights.iterations() == maxIterations)
                warnings.add("Component " + (extracted + 1) + " reached the NIPALS iteration limit. "
                        + "Inspect the fit or increase the iteration limit.");
            double[] w = weights.x(), c = weights.y();
            int pivot = 0;
            for (int j = 1; j < p; j++) if (Math.abs(w[j]) > Math.abs(w[pivot])) pivot = j;
            if (w[pivot] < 0) {
                divide(w, -1);
                divide(c, -1);
            }
            double[] t = xr.operate(w);
            double[] u = yr.operate(c);
            divide(u, dot(c, c));
            double tt = dot(t, t);
            double[] px = crossProduct(xr, t);
            double[] qy = crossProduct(yr, t);
            divide(px, tt);
            divide(qy, tt);
            subtractRankOne(xr, t, px);
            subtractRankOne(yr, t, qy);
            xWeights.setColumn(extracted, w);
            yWeights.setColumn(extracted, c);
            xScores.setColumn(extracted, t);
            yScores.setColumn(extracted, u);
            xLoadings.setColumn(extracted, px);
            yLoadings.setColumn(extracted, qy);
        }

        RealMatrix xRotations = rotations(xWeights, xLoadings);
        RealMatrix yRotations = rotations(yWeights, yLoadings);
        double[][] coefficients = yLoadings.multiply(xRotations.transpose()).getData();
        for (int a = 0; a < q; a++) {
            for (int j = 0; j < p; j++) {
                coefficients[a][j] *= yStd[a];
                if (version.equals("1.7.1")) coefficients[a][j] /= xStd[j];
                finite(coefficients[a][j], "coefficient");
            }
        }
        double[] vip = importance(xScores, yLoadings, xWeights, extracted);
        if (Double.isNaN(vip[0]))
            warnings.add("The fitted components explain zero response variation. All VIP values are undefined.");
        return new Fit(xScores.getData(), yScores.getData(), xWeights.getData(), yWeights.getData(),
                xLoadings.getData(), yLoadings.getData(), xRotations.getData(), yRotations.getData(),
                coefficients, xMean, yMean, xStd, yStd, vip, Arrays.copyOf(iterations, extracted),
                List.copyOf(warnings), version);
    }

    private record Weights(double[] x, double[] y, int iterations) {}

    private static Weights extract(Array2DRowRealMatrix x, Array2DRowRealMatrix y, double[] u, double tolerance, int limit) {
        double[] previous = new double[x.getColumnDimension()];
        Arrays.fill(previous, 100);
        for (int step = 0; step < limit; step++) {
            double[] w = crossProduct(x, u);
            divide(w, dot(u, u));
            divide(w, Math.sqrt(dot(w, w)) + EPS);
            double[] t = x.operate(w);
            double[] c = crossProduct(y, t);
            divide(c, dot(t, t));
            double change = 0;
            for (int j = 0; j < w.length; j++) {
                double d = w[j] - previous[j];
                change += d * d;
            }
            if (change < tolerance || c.length == 1 || step + 1 == limit)
                return new Weights(w, c, step + 1);
            u = y.operate(c);
            divide(u, dot(c, c) + EPS);
            previous = w;
        }
        throw new IllegalStateException("PLS extraction requires at least one iteration");
    }

    /** Suppress whole residual columns under the estimator's 10-epsilon threshold before choosing a seed. */
    private static double[] firstResponse(RealMatrix y) {
        double[] first = null;
        for (int a = 0; a < y.getColumnDimension(); a++) {
            double[] column = y.getColumn(a);
            double max = 0;
            for (double v : column) max = Math.max(max, Math.abs(v));
            if (max < 10 * EPS) {
                Arrays.fill(column, 0);
                y.setColumn(a, column);
            } else if (first == null) {
                first = column;
            }
        }
        return first;
    }

    private static Array2DRowRealMatrix center(double[][] data, boolean scale, double[] mean, double[] std) {
        int n = data.length;
        for (double[] row : data)
            for (int j = 0; j < mean.length; j++) mean[j] += row[j];
        for (int j = 0; j < mean.length; j++) mean[j] = finite(mean[j] / n, "mean");
        double[][] centered = new double[n][mean.length];
        double[] residualMean = new double[mean.length];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < mean.length; j++) {
                centered[i][j] = finite(data[i][j] - mean[j], "centering");
                residualMean[j] += centered[i][j];
            }
        }
        Arrays.fill(std, 1);
        if (scale) {
            double[] squared = new double[mean.length];
            for (int j = 0; j < mean.length; j++) residualMean[j] /= n;
            for (double[] row : centered) {
                for (int j = 0; j < mean.length; j++) {
                    double d = row[j] - residualMean[j];
                    squared[j] += d * d;
                }
            }
            for (int j = 0; j < mean.length; j++) {
                double sd = finite(Math.sqrt(squared[j] / (n - 1)), "standard deviation");
                if (sd > 0) std[j] = sd;
            }
            for (double[] row : centered)
                for (int j = 0; j < mean.length; j++) row[j] /= std[j];
        }
        return new Array2DRowRealMatrix(centered, false);
    }

    /** Read each feature row sequentially. Every covariance still sums samples in their original order. */
    private static double[] crossProduct(Array2DRowRealMatrix matrix, double[] scores) {
        double[][] rows = matrix.getDataRef();
        double[] product = new double[matrix.getColumnDimension()];
        for (int i = 0; i < rows.length; i++) {
            double score = scores[i];
            double[] row = rows[i];
            for (int j = 0; j < row.length; j++) product[j] += row[j] * score;
        }
        return product;
    }

    private static void subtractRankOne(Array2DRowRealMatrix residual, double[] scores, double[] loadings) {
        double[][] rows = residual.getDataRef();
        for (int i = 0; i < rows.length; i++) {
            double[] row = rows[i];
            double score = scores[i];
            for (int j = 0; j < row.length; j++) row[j] -= score * loadings[j];
        }
    }

    private static RealMatrix rotations(RealMatrix weights, RealMatrix loadings) {
        RealMatrix cross = loadings.transpose().multiply(weights);
        var svd = new SingularValueDecomposition(cross);
        double[] singular = svd.getSingularValues();
        double cutoff = singular.length * EPS * singular[0];
        RealMatrix inverse = svd.getV();
        // SciPy pinv discards singular values at or below max(shape) * eps * largest.
        for (int j = 0; j < singular.length; j++) {
            for (int i = 0; i < singular.length; i++) {
                double value = singular[j] > cutoff ? inverse.getEntry(i, j) / singular[j] : 0;
                inverse.setEntry(i, j, value);
            }
        }
        return weights.multiply(inverse.multiply(svd.getUT()));
    }

    /** VIP uses the squared Frobenius norm of each fitted rank-one response contribution, t times q transpose. */
    private static double[] importance(RealMatrix scores, RealMatrix loadings, RealMatrix weights, int extracted) {
        int p = weights.getRowDimension();
        double[] values = new double[p];
        double total = 0;
        for (int k = 0; k < extracted; k++) {
            double[] t = scores.getColumn(k), q = loadings.getColumn(k), w = weights.getColumn(k);
            double explained = finite(dot(t, t) * dot(q, q), "VIP component sum of squares");
            double normSquared = dot(w, w);
            for (int j = 0; j < p; j++) values[j] += (w[j] * w[j] / normSquared) * explained;
            total += explained;
        }
        finite(total, "VIP total sum of squares");
        if (total == 0) Arrays.fill(values, Double.NaN);
        else for (int j = 0; j < p; j++) values[j] = Math.sqrt((values[j] / total) * p);
        return values;
    }

    private static double[][] transform(double[][] data, double[] mean, double[] std, double[][] rotation) {
        checkMatrix(data, mean.length, "projection");
        double[][] scores = new double[data.length][rotation[0].length];
        for (int i = 0; i < data.length; i++) {
            for (int j = 0; j < mean.length; j++) {
                double value = (data[i][j] - mean[j]) / std[j];
                for (int k = 0; k < scores[i].length; k++) scores[i][k] += value * rotation[j][k];
            }
            for (double score : scores[i]) finite(score, "projection");
        }
        return scores;
    }

    private static int checkMatrix(double[][] data, int columns, String kind) {
        if (data == null || data.length == 0 || data[0] == null || data[0].length == 0)
            throw new IllegalArgumentException("Supply a nonempty " + kind + " matrix");
        if (columns < 0) columns = data[0].length;
        for (double[] row : data) {
            if (row == null || row.length != columns) throw new IllegalArgumentException("Invalid " + kind + " column count");
            for (double value : row) {
                if (!Double.isFinite(value)) throw new IllegalArgumentException("Supply finite " + kind + " values");
            }
        }
        return columns;
    }

    private static double dot(double[] a, double[] b) {
        double sum = 0;
        for (int i = 0; i < a.length; i++) sum += a[i] * b[i];
        return finite(sum, "inner product");
    }

    private static void divide(double[] vector, double denominator) {
        if (denominator == 0 || !Double.isFinite(denominator))
            throw new IllegalArgumentException("Undefined PLS direction. Check predictor/response covariance, scale or component count");
        for (int j = 0; j < vector.length; j++) vector[j] = finite(vector[j] / denominator, "normalization");
    }

    private static double finite(double value, String operation) {
        if (!Double.isFinite(value)) throw new IllegalArgumentException("Nonfinite PLS " + operation + ". Rescale the inputs");
        return value;
    }
}
