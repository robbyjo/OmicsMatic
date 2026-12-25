/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.math.BigDecimal;
import java.math.MathContext;
import java.math.RoundingMode;
import java.util.*;

/** The pam50.robust branch of genefu's molecular.subtyping. Features are rows. */
final class Pam50 {
    private Pam50() {}
    static final List<String> LABELS = List.of("Basal", "Her2", "LumA", "LumB", "Normal");

    record Gene(String probe, String entrez, double[] centroids) {}
    record Prediction(String rawSubtype, String subtype, double[] cor, double[] prob,
                      int[] crisp, int usable) {}
    record Result(List<String> probes, List<Gene> genes, double[][] profiles,
                  List<Prediction> predictions, long missing, boolean tooSparse) {}

    static Result predict(List<Gene> model, Map<String,double[]> expression, Map<String,String> mapping) {
        if (expression.isEmpty()) throw new IllegalArgumentException("Provide a nonempty expression matrix");
        int samples = expression.values().iterator().next().length;
        if (samples < 2) throw new IllegalArgumentException("Robust rescaling needs a cohort of at least two samples");
        for (double[] row : expression.values()) {
            if (row.length != samples || Arrays.stream(row).anyMatch(Double::isInfinite))
                throw new IllegalArgumentException("Check expression row lengths and replace infinite input values");
        }
        var selected = new ArrayList<String>();
        var matched = new ArrayList<Gene>();
        var ids = new HashSet<String>();
        var byGene = mapping == null ? Map.<String,String>of() : bestProbes(expression, mapping);
        long missing = 0;
        for (Gene gene : model) {
            if (mapping != null && !ids.add(gene.entrez())) continue;
            String probe = mapping == null ? gene.probe() : byGene.get(gene.entrez());
            if (probe == null || !expression.containsKey(probe)) continue;
            selected.add(probe);
            matched.add(gene);
            missing += Arrays.stream(expression.get(probe)).filter(Double::isNaN).count();
        }
        int size = selected.size();
        if (size == 0)
            throw new IllegalArgumentException("No shared features. Check exact model names or supply --mapping with matching Entrez IDs");
        boolean tooSparse = missing / ((double)size * samples) > 0.9;
        double[][] profiles = new double[size][];
        for (int i = 0; i < size; i++) {
            profiles[i] = tooSparse ? missingValues(samples) : robust(expression.get(selected.get(i)));
        }
        var predictions = new ArrayList<Prediction>(samples);
        for (int j = 0; j < samples; j++) predictions.add(classify(matched, profiles, j, tooSparse));
        return new Result(selected, matched, profiles, predictions, missing, tooSparse);
    }

    private static Map<String,String> bestProbes(Map<String,double[]> rows, Map<String,String> mapping) {
        var selected = new HashMap<String,String>();
        var scores = new HashMap<String,Double>();
        for (var entry : rows.entrySet()) {
            String id = mapping.get(entry.getKey());
            if (id == null || id.equals("NA")) continue;
            double[] row = entry.getValue();
            var stats = Arrays.stream(row).filter(Double::isFinite).summaryStatistics();
            long n = stats.getCount();
            if (n == 0) continue;
            double score = Double.NEGATIVE_INFINITY;
            if (n > 1) {
                double mean = stats.getAverage();
                double ss = 0;
                for (double value : row) if (!Double.isNaN(value)) ss += (value - mean) * (value - mean);
                score = Math.sqrt(ss / (n - 1)) * (1 + Math.log((row.length + 1.0) / (row.length - n + 1.0)));
                // geneid.map sorts after a mixed character/numeric cbind in R.
                if (Double.isFinite(score))
                    score = BigDecimal.valueOf(score).round(new MathContext(15, RoundingMode.HALF_EVEN)).doubleValue();
            }
            if (!scores.containsKey(id) || score > scores.get(id)) {
                scores.put(id, score);
                selected.put(id, entry.getKey());
            }
        }
        return selected;
    }

    private static double[] robust(double[] row) {
        double[] sorted = Arrays.stream(row).filter(Double::isFinite).sorted().toArray();
        if (sorted.length == 0) return missingValues(row.length);
        double lo = quantile(sorted, 0.025), hi = quantile(sorted, 0.975);
        double[] result = new double[row.length];
        // No clipping. At zero range, NaN is missing but +/-Inf participates in ranks.
        for (int i = 0; i < result.length; i++)
            result[i] = ((row[i] - lo) / (hi - lo) - 0.5) * 2;
        return result;
    }

    private static double quantile(double[] sorted, double p) {
        double index = 1 + (sorted.length - 1) * p;
        int left = (int) index;
        double f = index - left;
        double a = sorted[left - 1];
        if (f == 0 || a == sorted[left]) return a;
        return (1 - f) * a + f * sorted[left];
    }

    private static double[] missingValues(int n) {
        double[] values = new double[n];
        Arrays.fill(values, Double.NaN);
        return values;
    }

    private static Prediction classify(List<Gene> genes, double[][] profiles, int sample, boolean tooSparse) {
        int k = LABELS.size();
        double[] cor = missingValues(k), prob = missingValues(k);
        int[] crisp = new int[k];
        int n = 0;
        double[] x = new double[genes.size()];
        double[][] y = new double[k][genes.size()];
        for (int i = 0; i < genes.size(); i++) {
            if (Double.isNaN(profiles[i][sample])) continue;
            x[n] = profiles[i][sample];
            for (int j = 0; j < k; j++) y[j][n] = genes.get(i).centroids()[j];
            n++;
        }
        int best = 0;
        double total = 0;
        if (n > 3) {
            double[] rx = centeredRanks(x, n);
            for (int j = 0; j < k; j++) {
                cor[j] = correlation(rx, centeredRanks(y[j], n));
                if (Double.isNaN(cor[j])) continue;
                if (Double.isNaN(cor[best]) || cor[j] > cor[best]) best = j;
                total += Math.max(0, cor[j]);
            }
        }
        if (total > 0) {
            for (int j = 0; j < k; j++) prob[j] = Math.max(0, cor[j]) / total;
            crisp[best] = 1;
        }
        // order(..., na.last=TRUE)[1] picks the first class on all-NA rows.
        // Keep that source artifact for auditing only.
        return new Prediction(tooSparse ? "NA" : LABELS.get(best),
                total > 0 ? LABELS.get(best) : "NA", cor, prob, crisp, n);
    }

    private static double[] centeredRanks(double[] values, int n) {
        Integer[] order = new Integer[n];
        for (int i = 0; i < n; i++) order[i] = i;
        Arrays.sort(order, Comparator.comparingDouble(i -> values[i]));
        double[] ranks = new double[n];
        int start = 0;
        while (start < n) {
            int end = start + 1;
            while (end < n && values[order[start]] == values[order[end]]) end++;
            for (int i = start; i < end; i++) ranks[order[i]] = (start + end - n) / 2.0;
            start = end;
        }
        return ranks;
    }

    private static double correlation(double[] x, double[] y) {
        double xy = 0, xx = 0, yy = 0;
        for (int i = 0; i < x.length; i++) {
            xy += x[i] * y[i];
            xx += x[i] * x[i];
            yy += y[i] * y[i];
        }
        return xy / Math.sqrt(xx * yy);
    }
}
