/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.List;
import java.util.Map;
import jdistlib.HyperGeometric;

/** Statistics from GWAS_E2G_benchmarking v1.0 helpful_math.R. */
final class GwasE2gMetrics {
    private GwasE2gMetrics() { }

    static final String GWAS = "nVariantsOverlappingEnhancers";
    static final String ALL = "nVariantsTotal";
    static final String COMMON = "nCommonVariantsOverlappingEnhancers";
    static final String BACKGROUND = "nCommonVariantsTotal";
    static final List<String> OVERLAP_STATS = List.of("recall", "enrichment", "SE_log_enr",
            "CI_enr_low", "CI_enr_high", "p_enr", "p_adjust_enr", "recall_adjust",
            "SE_recall", "CI_recall_low", "CI_recall_high");

    static String number(double value) {
        if (Double.isNaN(value)) return "NA";
        if (Double.isInfinite(value)) return value > 0 ? "Inf" : "-Inf";
        return Double.toString(value);
    }

    static void writeRate(Map<String,String> row, String name, long positives, long total, double z) {
        double raw = positives / (double) total;
        double adjusted = (positives + 2.0) / (total + 4.0);
        double se = Math.sqrt(adjusted * (1 - adjusted) / (total + 4.0));
        row.put(name, number(raw));
        row.put(name + "_adjust", number(adjusted));
        row.put("SE_" + name, number(se));
        row.put("CI_" + name + "_low", number(raw - z * se));
        row.put("CI_" + name + "_high", number(raw + z * se));
    }

    static void overlap(Map<String,String> row, long hits, long variants, long common, long background, double z) {
        if (hits < 0 || hits > variants || common < 0 || common > background) {
            throw new IllegalArgumentException("Overlapping variant counts must be between zero and their corresponding totals");
        }
        row.put(GWAS, Long.toString(hits));
        row.put(ALL, Long.toString(variants));
        row.put(COMMON, Long.toString(common));
        row.put(BACKGROUND, Long.toString(background));
        writeRate(row, "recall", hits, variants, z);
        double enrichment = (hits / (double) variants) / (common / (double) background);
        // The original puts only the first term inside the square root.
        double se = Math.sqrt(((variants - hits) / (double) hits) / variants)
                + ((background - common) / (double) common) / background;
        row.put("enrichment", number(enrichment));
        row.put("SE_log_enr", number(se));
        row.put("CI_enr_low", number(Math.exp(Math.log(enrichment) - z * se)));
        row.put("CI_enr_high", number(Math.exp(Math.log(enrichment) + z * se)));
        // phyper(q, ..., lower.tail=FALSE) tests X strictly greater than q.
        row.put("p_enr", number(HyperGeometric.cumulative(hits, variants, background,
                (double) hits + common, false, false)));
    }

    static void bonferroni(List<Map<String,String>> family) {
        for (var row : family) {
            String raw = row.get("p_enr");
            row.put("p_adjust_enr", raw.equals("NA") ? "NA"
                    : number(Math.min(1.0, Double.parseDouble(raw) * family.size())));
        }
    }
}
