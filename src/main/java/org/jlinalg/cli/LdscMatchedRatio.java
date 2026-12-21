/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.util.Arrays;

/** Delta-method fold enrichment conditional on a fixed set of matched control draws. */
final class LdscMatchedRatio {
    private static final double Z95 = 1.959963984540054;

    private LdscMatchedRatio() {}

    record Result(double observed, double controlMean, double observedSe, double controlSe,
                  double covariance, double controlMcSe, double fold, double se,
                  double lower95, double upper95, boolean weakDenominator) {}

    /** Fit zero is the observed annotation. Every column omits the same block across fits. */
    static Result compute(double[] full, double[][] deletes) throws IOException {
        if (full == null || full.length < 3 || deletes == null || deletes.length != full.length)
            throw new IOException("Supply an observed fit and at least two controls with matching delete rows");
        if (deletes[0] == null || deletes[0].length < 2)
            throw new IOException("At least two paired jackknife blocks are required");
        int blocks = deletes[0].length;
        for (int i = 0; i < full.length; i++) {
            if (deletes[i] == null || deletes[i].length != blocks)
                throw new IOException("Inconsistent paired jackknife block count at fit " + i);
            finite(full[i], "full fit");
            for (double value : deletes[i]) finite(value, "delete estimate");
        }

        int draws = full.length - 1;
        double x = full[0];
        double[] controls = Arrays.copyOfRange(full, 1, full.length);
        double y = mean(controls);
        if (y == 0) throw new IOException("Zero matched-control mean makes fold enrichment undefined");
        double fold = divide(x, y, "fold enrichment");
        // Sampling variability across draws is distinct from uncertainty across omitted blocks.
        center(controls);
        double mc = scaledNorm(controls, 1.0 / draws / (draws - 1));

        double[] dx = deletes[0].clone();
        double[] dy = new double[blocks];
        for (int b = 0; b < blocks; b++) {
            for (int i = 0; i < draws; i++) controls[i] = deletes[i + 1][b];
            dy[b] = mean(controls);
        }
        center(dx);
        center(dy);

        // Apply the gradient at the full estimates to each pair. Do not subtract
        // three nearly equal variance terms, or divide by a delete's control mean.
        // Exact products avoid both intermediate exponent loss and cancellation.
        BigDecimal numerator = new BigDecimal(x), denominator = new BigDecimal(y);
        BigDecimal square = denominator.multiply(denominator);
        BigDecimal cross = BigDecimal.ZERO;
        double[] linearized = new double[blocks];
        for (int b = 0; b < blocks; b++) {
            BigDecimal u = new BigDecimal(dx[b]), v = new BigDecimal(dy[b]);
            cross = cross.add(u.multiply(v));
            BigDecimal change = u.multiply(denominator).subtract(v.multiply(numerator));
            linearized[b] = checked(change.divide(square, MathContext.DECIMAL128), "fold gradient");
        }
        double covariance = checked(cross.multiply(BigDecimal.valueOf(blocks - 1L))
                .divide(BigDecimal.valueOf(blocks), MathContext.DECIMAL128), "jackknife covariance");
        double factor = (blocks - 1.0) / blocks;
        double xSe = scaledNorm(dx, factor);
        double ySe = scaledNorm(dy, factor);
        double se = scaledNorm(linearized, factor);
        return new Result(x, y, xSe, ySe, covariance, mc, fold, se,
                finite(Math.fma(-Z95, se, fold), "lower confidence limit"),
                finite(Math.fma(Z95, se, fold), "upper confidence limit"),
                Math.abs(y) <= Z95 * ySe);
    }

    /** Shift before centering so small changes around a large common offset survive. */
    private static void center(double[] values) throws IOException {
        double origin = values[0];
        for (int i = 0; i < values.length; i++)
            values[i] = finite(values[i] - origin, "centered estimate");
        double average = mean(values);
        for (int i = 0; i < values.length; i++)
            values[i] = finite(values[i] - average, "centered residual");
    }

    private static double mean(double[] values) throws IOException {
        var sum = new Sum();
        for (double value : values) sum.add(value);
        double total = sum.value();
        if (Double.isFinite(total)) return divide(total, values.length, "mean");
        // A finite average can have a sum too large for double.
        BigDecimal exact = BigDecimal.ZERO;
        for (double value : values) exact = exact.add(new BigDecimal(value));
        return checked(exact.divide(BigDecimal.valueOf(values.length), MathContext.DECIMAL128), "mean");
    }

    /** sqrt(factor * sum(values^2)) without squaring the largest or smallest magnitude. */
    private static double scaledNorm(double[] values, double factor) throws IOException {
        double scale = 0;
        for (double value : values) scale = Math.max(scale, Math.abs(value));
        if (scale == 0) return 0;
        var squares = new Sum();
        for (double value : values) {
            double unit = value / scale;
            squares.add(unit * unit);
        }
        double result = finite(scale * Math.sqrt(factor * squares.value()), "standard error");
        if (result == 0) throw new IOException("Underflow in standard error");
        return result;
    }

    private static double divide(double x, double y, String field) throws IOException {
        double result = finite(x / y, field);
        if (result == 0 && x != 0) throw new IOException("Underflow in " + field);
        return result;
    }

    private static double checked(BigDecimal value, String field) throws IOException {
        double result = finite(value.doubleValue(), field);
        if (result == 0 && value.signum() != 0) throw new IOException("Underflow in " + field);
        return result;
    }

    private static double finite(double value, String field) throws IOException {
        if (!Double.isFinite(value)) throw new IOException("Nonfinite or out-of-range " + field);
        return value;
    }

    /** Neumaier summation, including cancellation between signed estimates. */
    private static final class Sum {
        private double sum, correction;

        void add(double value) {
            double next = sum + value;
            correction += Math.abs(sum) >= Math.abs(value)
                    ? (sum - next) + value : (value - next) + sum;
            sum = next;
        }

        double value() { return sum + correction; }
    }
}
