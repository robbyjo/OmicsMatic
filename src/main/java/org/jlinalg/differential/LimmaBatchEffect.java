/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.differential;

import java.util.Arrays;

/**
 * Row-wise limma removeBatchEffect on a prepared log-expression matrix.
 * Supply a numeric, sample-major model with retained columns first, followed
 * by the nuisance columns to subtract. No intercept is added here.
 */
public final class LimmaBatchEffect {
    private final double[][] design;
    private final int keep, width;
    private final ExpressionQr complete;
    private final boolean robust;

    /** Output arrays belong to the caller. NaN denotes a missing value or unestimated coefficient. */
    public record Fit(double[] adjusted, double[] coefficients, int observations,
                      int rank, int iterations, boolean converged) {}

    /**
     * @param model finite sample-by-term design, copied on construction
     * @param retained number of initial columns whose contributions to preserve
     * @param robust use the default Huber M-estimator in limma's robust fit
     */
    public LimmaBatchEffect(double[][] model, int retained, boolean robust) {
        complete = new ExpressionQr(model, false);
        width = model[0].length;
        if (retained < 1 || retained >= width)
            throw new IllegalArgumentException("Specify retained and nuisance columns");
        design = Arrays.stream(model).map(double[]::clone).toArray(double[][]::new);
        keep = retained;
        this.robust = robust;
    }

    /**
     * Estimate a single feature. Missing observations and missing or nonpositive
     * precision weights are omitted from the fit. Finite values are corrected
     * even where a weight was excluded. Neither input is modified.
     * @param expression one value per sample, NaN for missing observations
     * @param weights optional precision weights in the same order, or null
     * @return the adjusted feature and fit diagnostics
     */
    public Fit fit(double[] expression, double[] weights) {
        if (expression == null || expression.length != design.length
                || weights != null && weights.length != design.length)
            throw new IllegalArgumentException("Expected one expression and weight per sample");
        int used = 0;
        for (int i = 0; i < design.length; i++) {
            if (Double.isInfinite(expression[i]) || weights != null && Double.isInfinite(weights[i]))
                throw new IllegalArgumentException("Infinite expression or weight");
            if (usable(expression, weights, i)) used++;
        }
        if (used == 0 || robust && used <= width) {
            double[] beta = new double[width];
            Arrays.fill(beta, Double.NaN);
            return new Fit(expression.clone(), beta, used, 0, 0, false);
        }
        double[][] x = design;
        double[] y = expression.clone();
        ExpressionQr qr = complete;
        if (used != design.length || weights != null) {
            x = new double[used][width];
            y = new double[used];
            for (int i = 0, k = 0; i < design.length; i++) {
                if (!usable(expression, weights, i)) continue;
                double scale = weights == null ? 1 : Math.sqrt(weights[i]);
                y[k] = finite(expression[i] * scale);
                for (int j = 0; j < width; j++) x[k][j] = design[i][j] * scale;
                k++;
            }
            qr = new ExpressionQr(x, false);
        }
        if (!robust) return adjust(expression, qr.solve(y, false), used, qr.rank(), 0, true);
        if (qr.rank() != width)
            throw new IllegalArgumentException("Singular robust model. Remove confounded terms or check missing data");

        // Prior precision weights have already been applied to x and y. Huber
        // reweighting acts on residuals in this precision-scaled space.
        double[] residuals = y.clone();
        double[] beta = qr.solve(residuals, true);
        double[][] next = new double[used][width];
        double[] response = new double[used], magnitude = new double[used];
        for (int step = 1; step <= 20; step++) {
            for (int i = 0; i < used; i++) magnitude[i] = Math.abs(residuals[i]);
            Arrays.sort(magnitude);
            double scale = (magnitude[(used - 1) / 2] + magnitude[used / 2]) / 2 / 0.6745;
            if (scale == 0) return adjust(expression, beta, used, width, step - 1, true);
            for (int i = 0; i < used; i++) {
                double root = Math.sqrt(Math.min(1, 1.345 / Math.abs(residuals[i] / scale)));
                magnitude[i] = root;
                response[i] = y[i] * root;
                for (int j = 0; j < width; j++) next[i][j] = x[i][j] * root;
            }
            ExpressionQr update = new ExpressionQr(next, false);
            if (update.rank() != width)
                throw new IllegalArgumentException("Singular reweighted robust model. Check design and weights");
            beta = update.solve(response, true);
            double change = 0, previous = 0;
            for (int i = 0; i < used; i++) {
                double old = residuals[i];
                residuals[i] = finite(response[i] / magnitude[i]);
                double diff = residuals[i] - old;
                change += diff * diff;
                previous += old * old;
            }
            if (Math.sqrt(finite(change) / Math.max(1e-20, finite(previous))) <= 1e-4)
                return adjust(expression, beta, used, width, step, true);
        }
        return adjust(expression, beta, used, width, 20, false);
    }

    private static boolean usable(double[] y, double[] w, int i) {
        return !Double.isNaN(y[i]) && (w == null || w[i] > 0);
    }

    private static double finite(double x) {
        if (!Double.isFinite(x)) throw new IllegalArgumentException("Numeric overflow. Check the data scale");
        return x;
    }

    private Fit adjust(double[] expression, double[] beta, int used, int rank, int steps, boolean converged) {
        double[] adjusted = expression.clone();
        for (int i = 0; i < adjusted.length; i++) {
            if (Double.isNaN(adjusted[i])) continue;
            double effect = 0;
            for (int j = keep; j < width; j++)
                if (!Double.isNaN(beta[j])) effect += beta[j] * design[i][j];
            adjusted[i] = finite(adjusted[i] - effect);
        }
        return new Fit(adjusted, beta, used, rank, steps, converged);
    }
}
