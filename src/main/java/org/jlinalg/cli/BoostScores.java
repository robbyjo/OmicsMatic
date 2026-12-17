/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** Held-out classifier scores with the zero_division=0 convention for uncalled classes. */
final class BoostScores {
    private BoostScores() {}

    record Line(String label, double precision, double recall, double f1, int support) {}
    record Report(Map<String,Double> metrics, List<Line> lines) {}

    /** Labels index columns from zero. The binary positive class is C2. */
    static Report evaluate(int[] y, double[][] probs, int positive) throws IOException {
        if (y == null || probs == null || y.length == 0 || y.length != probs.length || probs[0] == null)
            throw new IOException("Supply a probability row per observed class and at least one observation");
        int k = probs[0].length;
        if (k < 2 || k > 32) throw new IOException("Supply 2 to 32 class probability columns");
        if (positive != (k == 2 ? 1 : -1))
            throw new IOException("Use positive class index 1 for binary scores and -1 for multiclass scores");

        int[] guess = new int[y.length];
        int[] support = new int[k], called = new int[k], hits = new int[k];
        for (int i = 0; i < y.length; i++) {
            if (probs[i] == null || probs[i].length != k || y[i] < 0 || y[i] >= k)
                throw new IOException("Check class and probability column count at row " + (i + 1));
            // Strict comparison keeps the earliest class on a tie.
            for (int c = 1; c < k; c++)
                if (probs[i][c] > probs[i][guess[i]]) guess[i] = c;
            support[y[i]]++;
            called[guess[i]]++;
            if (guess[i] == y[i]) hits[y[i]]++;
        }
        for (int c = 0; c < k; c++)
            if (support[c] == 0)
                throw new IOException("Include class C" + (c + 1) + " in every evaluation partition");

        // ForestMetrics checks finite, bounded, normalized probabilities before scoring.
        var scores = ForestMetrics.classification(y, guess, probs, positive);
        var lines = new ArrayList<Line>(k + 2);
        for (int c = 0; c < k; c++) {
            double precision = called[c] == 0 ? 0 : (double) hits[c] / called[c];
            double recall = (double) hits[c] / support[c];
            double f1 = 2.0 * hits[c] / (support[c] + (double) called[c]);
            lines.add(new Line("C" + (c + 1), precision, recall, f1, support[c]));
        }
        Line macro = summary(lines, y.length, false), weighted = summary(lines, y.length, true);
        lines.add(macro);
        lines.add(weighted);
        var metrics = new LinkedHashMap<String,Double>();
        metrics.put("accuracy", scores.get("accuracy"));
        metrics.put("macro_f1", macro.f1());
        metrics.put("weighted_f1", weighted.f1());
        if (positive == 1) {
            metrics.put("roc_auc", scores.get("auc"));
            metrics.put("average_precision", averagePrecision(y, probs, support[1]));
            metrics.put("precision", lines.get(1).precision());
            metrics.put("recall", lines.get(1).recall());
            metrics.put("f1", lines.get(1).f1());
            metrics.put("specificity", lines.get(0).recall());
            metrics.put("balanced_accuracy", scores.get("macro_recall"));
        }
        return new Report(Collections.unmodifiableMap(metrics), List.copyOf(lines));
    }

    private static Line summary(List<Line> lines, int n, boolean weighted) {
        double precision = 0, recall = 0, f1 = 0;
        for (Line line : lines) {
            int weight = weighted ? line.support() : 1;
            precision += weight * line.precision();
            recall += weight * line.recall();
            f1 += weight * line.f1();
        }
        int denominator = weighted ? n : lines.size();
        return new Line(weighted ? "weighted avg" : "macro avg",
                precision / denominator, recall / denominator, f1 / denominator, n);
    }

    // Sum precision times the increase in recall at each distinct positive score.
    // All observations tied at the threshold enter together, including signed zeroes.
    private static double averagePrecision(int[] y, double[][] probs, int count) {
        double[] pos = new double[count], neg = new double[y.length - count];
        int p = 0, n = 0;
        for (int i = 0; i < y.length; i++) {
            if (y[i] == 1) pos[p++] = probs[i][1];
            else neg[n++] = probs[i][1];
        }
        Arrays.sort(pos);
        Arrays.sort(neg);
        double total = 0;
        while (p > 0) {
            double threshold = pos[p - 1];
            int previous = p;
            while (p > 0 && pos[p - 1] == threshold) p--;
            while (n > 0 && neg[n - 1] >= threshold) n--;
            double precision = (double) (count - p) / (y.length - p - n);
            total += (previous - p) * precision;
        }
        return total / count;
    }

    static Map<String,Double> mean(List<Map<String,Double>> rows) throws IOException {
        return aggregate(rows, false);
    }

    static Map<String,Double> median(List<Map<String,Double>> rows) throws IOException {
        return aggregate(rows, true);
    }

    private static Map<String,Double> aggregate(List<Map<String,Double>> rows, boolean median) throws IOException {
        if (rows == null || rows.isEmpty() || rows.get(0) == null || rows.get(0).isEmpty())
            throw new IOException("Supply at least one nonempty score row");
        var keys = rows.get(0).keySet();
        for (String key : keys)
            if (key == null || key.isBlank()) throw new IOException("Supply nonempty metric names");
        for (var row : rows)
            if (row == null || !keys.equals(row.keySet()))
                throw new IOException("Use the same metrics in every score row");

        var result = new LinkedHashMap<String,Double>();
        double[] values = new double[rows.size()];
        for (String key : keys) {
            int i = 0;
            for (var row : rows) {
                Double value = row.get(key);
                if (value == null || !Double.isFinite(value))
                    throw new IOException("Expected a finite " + key + " at score row " + (i + 1));
                values[i++] = value;
            }
            if (median) {
                Arrays.sort(values);
                int mid = values.length / 2;
                result.put(key, values.length % 2 == 1 ? values[mid] : average(values, mid - 1, mid + 1));
            } else result.put(key, average(values, 0, values.length));
        }
        return Collections.unmodifiableMap(result);
    }

    private static double average(double[] values, int start, int end) {
        double mean = Arrays.stream(values, start, end).average().orElseThrow();
        if (Double.isFinite(mean)) return mean;
        // A finite mean can have an overflowing intermediate sum.
        double scale = Arrays.stream(values, start, end).map(Math::abs).max().orElseThrow();
        return scale * Arrays.stream(values, start, end).map(v -> v / scale).average().orElseThrow();
    }
}
