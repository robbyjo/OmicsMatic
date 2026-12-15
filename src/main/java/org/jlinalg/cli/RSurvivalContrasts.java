/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import jdistlib.Normal;
import org.jlinalg.survival.CoxResult;

/** Separate one-hypothesis Wald comparisons for fitted numeric Cox terms. */
final class RSurvivalContrasts {
    private RSurvivalContrasts() { }

    static Map<String,Map<String,Double>> read(Path file) throws IOException {
        var contrasts = new LinkedHashMap<String,Map<String,Double>>();
        try (var table = AnalysisFileSupport.open(file, "contrast", "term", "weight")) {
            for (var row : table) {
                String name = AnalysisFileSupport.field(row, "contrast");
                String term = AnalysisFileSupport.field(row, "term");
                if (name.isBlank() || term.isBlank()) {
                    throw new IOException("Supply a contrast name and an exact fitted term at row "
                            + row.getRecordNumber());
                }
                double weight = AnalysisFileSupport.number(AnalysisFileSupport.field(row, "weight"), "contrast weight");
                var weights = contrasts.computeIfAbsent(name, unused -> new LinkedHashMap<>());
                if (weights.putIfAbsent(term, weight) != null) {
                    throw new IOException("Repeated term " + term + " in contrast " + name);
                }
            }
        }
        if (contrasts.isEmpty()) throw new IOException("Provide at least one named contrast");
        for (var entry : contrasts.entrySet()) {
            if (entry.getValue().values().stream().allMatch(weight -> weight == 0))
                throw new IOException("Supply a nonzero weight in contrast " + entry.getKey());
        }
        return contrasts;
    }

    static void write(Path dir, Path file, List<String> terms, CoxResult fit,
                      double confidence, Map<String,Object> manifest) throws IOException {
        var input = AnalysisFileSupport.Pin.read(file);
        var indices = new LinkedHashMap<String,Integer>();
        for (int i = 0; i < terms.size(); i++) indices.put(terms.get(i), i);
        var contrasts = read(file);
        input.check();
        for (var weights : contrasts.values()) {
            for (String term : weights.keySet()) {
                if (!indices.containsKey(term)) throw new IOException("Unknown contrast term " + term
                        + ". Fitted terms: " + String.join(", ", terms));
            }
        }
        double critical = Normal.quantile((1 - confidence) / 2, 0, 1, false, false);
        double[] beta = fit.beta();
        double[] covariance = fit.covariance();
        try (var output = VariantScoreAnalysis.output(dir, "contrasts.tsv", "contrast", "estimate", "hazard_ratio",
                "std_error", "statistic", "p_value", "lower", "upper")) {
            for (var contrast : contrasts.entrySet()) {
                double estimate = 0, variance = 0;
                for (var left : contrast.getValue().entrySet()) {
                    int i = indices.get(left.getKey());
                    estimate += left.getValue() * beta[i];
                    for (var right : contrast.getValue().entrySet()) {
                        int j = indices.get(right.getKey());
                        variance += left.getValue() * right.getValue() * covariance[i * beta.length + j];
                    }
                }
                if (!Double.isFinite(estimate) || !Double.isFinite(variance) || variance <= 0) {
                    throw new IOException("Contrast " + contrast.getKey()
                            + " has an undefined estimate or nonpositive variance. Check the weights and fitted covariance.");
                }
                double se = Math.sqrt(variance);
                double z = estimate / se;
                double p = 2 * Normal.cumulative(-Math.abs(z), 0, 1, true, false);
                output.printRecord(contrast.getKey(), estimate, Math.exp(estimate), se, z, p,
                        Math.exp(estimate - critical * se), Math.exp(estimate + critical * se));
            }
        }
        manifest.put("contrasts_sha256", input.sha256());
        manifest.put("contrast_count", contrasts.size());
        manifest.put("contrast_inference", "separate two-sided Wald tests against zero with pointwise hazard-ratio intervals");
    }
}
