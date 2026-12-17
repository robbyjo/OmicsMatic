/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.stream.IntStream;

/** Scores a single set of matched observations and predictions without dropping rows. */
final class ForestMetrics {
    private ForestMetrics() {}

    static Map<String,Double> regression(double[] observed, double[] predicted) throws IOException {
        if (observed == null || predicted == null || observed.length == 0 || observed.length != predicted.length)
            throw new IOException("Supply one prediction per observed response and at least one row");
        int n = observed.length;
        double[] errors = new double[n];
        double scale = 0;
        for (int i = 0; i < n; i++) {
            if (!Double.isFinite(observed[i]) || !Double.isFinite(predicted[i]))
                throw new IOException("Expected finite responses and predictions at row " + (i + 1));
            errors[i] = Math.abs(observed[i] - predicted[i]);
            scale = Math.max(scale, errors[i]);
        }
        // A difference can overflow even if the final mean and RMS both fit.
        boolean halve = Double.isInfinite(scale);
        if (halve) {
            scale = 0;
            for (int i = 0; i < n; i++) {
                errors[i] = Math.abs(observed[i] / 2 - predicted[i] / 2);
                scale = Math.max(scale, errors[i]);
            }
        }
        if (scale > 0) {
            for (int i = 0; i < n; i++) errors[i] /= scale;
        }
        double rmse = scale * Math.sqrt(dot(errors, errors) / n);
        double mae = scale * (Arrays.stream(errors).sum() / n);
        if (halve) {
            rmse *= 2;
            mae *= 2;
        }
        if (!Double.isFinite(rmse) || !Double.isFinite(mae) || (scale > 0 && (rmse == 0 || mae == 0)))
            throw new IOException("Regression error is outside double precision. Rescale the responses and predictions");

        var result = new LinkedHashMap<String,Double>();
        result.put("rmse", rmse);
        result.put("mae", mae);
        // caret's default R-squared is the squared Pearson correlation.
        double[] x = centered(observed), y = centered(predicted);
        if (x != null && y != null) {
            double cross = dot(x, y);
            result.put("r_squared", Math.min(1, cross * cross / (dot(x, x) * dot(y, y))));
        }
        return result;
    }

    // Shift and scale to unit range before centering, preserving small variation at large offsets.
    private static double[] centered(double[] data) {
        var stats = Arrays.stream(data).summaryStatistics();
        double min = stats.getMin(), max = stats.getMax();
        if (min == max) return null;
        double[] values = new double[data.length];
        if (Double.isInfinite(max - min)) {
            double width = max / 2 - min / 2;
            for (int i = 0; i < data.length; i++) values[i] = (data[i] / 2 - min / 2) / width;
        } else {
            for (int i = 0; i < data.length; i++) values[i] = (data[i] - min) / (max - min);
        }
        double mean = Arrays.stream(values).sum() / values.length;
        for (int i = 0; i < values.length; i++) values[i] -= mean;
        return values;
    }

    private static double dot(double[] x, double[] y) {
        return IntStream.range(0, x.length).mapToDouble(i -> x[i] * y[i]).sum();
    }

    /** Classes index probability columns from zero. Use -1 to omit positive-class metrics. */
    static Map<String,Double> classification(int[] observed, int[] predicted, double[][] probabilities,
                                             int positive) throws IOException {
        if (observed == null || predicted == null || probabilities == null || observed.length == 0
                || observed.length != predicted.length || observed.length != probabilities.length)
            throw new IOException("Supply matched observed classes, predictions and probabilities for at least one row");
        if (probabilities[0] == null || probabilities[0].length < 2)
            throw new IOException("Supply at least two probability columns");
        int classes = probabilities[0].length;
        if (positive < -1 || positive >= classes) throw new IOException("Invalid positive class index");
        int[] support = new int[classes], hits = new int[classes];
        int correct = 0, called = 0;
        for (int i = 0; i < observed.length; i++) {
            int actual = observed[i], guess = predicted[i];
            if (actual < 0 || actual >= classes || guess < 0 || guess >= classes)
                throw new IOException("Class index outside probability columns at row " + (i + 1));
            double[] row = probabilities[i];
            if (row == null || row.length != classes)
                throw new IOException("Missing or inconsistent probability columns at row " + (i + 1));
            for (double p : row) {
                if (!(p >= 0 && p <= 1)) throw new IOException("Invalid probability at row " + (i + 1));
            }
            if (Math.abs(Arrays.stream(row).sum() - 1) > 1e-9)
                throw new IOException("Class probabilities must sum to one at row " + (i + 1));
            support[actual]++;
            if (guess == positive) called++;
            if (actual == guess) {
                hits[actual]++;
                correct++;
            }
        }

        var result = new LinkedHashMap<String,Double>();
        result.put("accuracy", (double) correct / observed.length);
        // Macro recall is defined over the full declared class set.
        if (Arrays.stream(support).allMatch(n -> n > 0)) {
            double total = IntStream.range(0, classes).mapToDouble(i -> (double) hits[i] / support[i]).sum();
            result.put("macro_recall", total / classes);
        }
        if (positive >= 0) {
            int count = support[positive], tp = hits[positive];
            if (count > 0 && count < observed.length)
                result.put("auc", auc(observed, probabilities, positive, count));
            if (called > 0) result.put("precision", (double) tp / called);
            if (count > 0) result.put("recall", (double) tp / count);
            if (called > 0 || count > 0) result.put("f1", 2.0 * tp / (called + (double) count));
        }
        return result;
    }

    // Mann-Whitney U with half credit for a tied pair. The two bounds move only forward.
    private static double auc(int[] labels, double[][] probabilities, int positive, int count) {
        double[] pos = new double[count], neg = new double[labels.length - count];
        int a = 0, b = 0;
        for (int i = 0; i < labels.length; i++) {
            double score = probabilities[i][positive];
            if (labels[i] == positive) pos[a++] = score;
            else neg[b++] = score;
        }
        Arrays.sort(pos);
        Arrays.sort(neg);
        long twiceU = 0;
        int lower = 0, upper = 0;
        for (double score : pos) {
            while (lower < neg.length && neg[lower] < score) lower++;
            upper = Math.max(upper, lower);
            while (upper < neg.length && neg[upper] == score) upper++;
            twiceU += (long) lower + upper;
        }
        return twiceU / (2.0 * pos.length * neg.length);
    }
}
