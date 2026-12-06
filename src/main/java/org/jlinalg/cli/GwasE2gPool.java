/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.GwasE2gMetrics.*;
import static org.jlinalg.cli.GwasE2gOverlapCli.*;

/** Pools the selected biosample/trait observations using the released plotting functions. */
final class GwasE2gPool {
    private GwasE2gPool() { }

    private record Group(String method, String split) { }
    private static final String TOTAL = "nCredibleSetsTotal";
    private static final String LINK_TP = "nCredibleSetsOverlappingEnhancersCorrectGene";
    private static final String LINK_PRED = "nCredibleSetsOverlappingEnhancersAnyGene";
    private static final String BASE_TP = "nCredibleSetGenePredictionsCorrect";
    private static final String BASE_PRED = "nCredibleSetGenePredictions";

    static void write(Map<String,String> opts, double z, Path target) throws IOException {
        String type = FollowupSupport.required(opts, "type");
        boolean link = type.equals("link"), baseline = type.equals("baseline");
        boolean gene = link || baseline, curve = type.equals("curve");
        if (!gene && !curve && !type.equals("overlap")) throw new IllegalArgumentException("Choose pool --type overlap, curve, link or baseline");
        String tp = link ? LINK_TP : BASE_TP, pred = link ? LINK_PRED : BASE_PRED;
        var counts = gene ? List.of(TOTAL,tp,pred) : List.of(ALL,GWAS,BACKGROUND,COMMON);
        var identifiers = new ArrayList<>(List.of("method"));
        if (curve) identifiers.add("threshold");
        if (link) identifiers.add("intersectPoPS");
        var columns = new ArrayList<>(identifiers);
        columns.addAll(counts);
        var sums = new LinkedHashMap<Group,long[]>();
        try (var t = new GwasE2gTsv(Path.of(FollowupSupport.required(opts, "input")), columns.toArray(String[]::new))) {
            while (t.next()) {
                String split = "";
                if (curve) {
                    double threshold = score(t.get("threshold"));
                    if (Double.isNaN(threshold)) throw new IllegalArgumentException("Missing pool threshold at line " + t.line());
                    split = number(threshold == 0 ? 0 : threshold);
                }
                if (link) split = bool(t.get("intersectPoPS"));
                var group = new Group(t.get("method"), split);
                long[] totals = sums.computeIfAbsent(group, unused -> new long[counts.size()]);
                long[] row = new long[counts.size()];
                for (int i = 0; i < row.length; i++) row[i] = count(t.get(counts.get(i)), counts.get(i));
                // Baseline PoPS counts distinct scored records as correct, but predicts distinct gene pairs.
                if ((link && row[1] > row[2]) || (!gene && (row[1] > row[0] || row[3] > row[2]))) {
                    throw new IllegalArgumentException("Inconsistent counts in pooled input at line " + t.line());
                }
                for (int i = 0; i < row.length; i++) totals[i] = Math.addExact(totals[i], row[i]);
            }
        }

        var rows = new ArrayList<Map<String,String>>();
        Map<String,List<Map<String,String>>> families = new HashMap<>();
        for (var entry : sums.entrySet()) {
            Group group = entry.getKey();
            long[] v = entry.getValue();
            Map<String,String> row = new LinkedHashMap<>();
            row.put("method", group.method());
            if (curve) row.put("threshold", group.split());
            if (gene) {
                if (link) row.put("intersectPoPS", group.split());
                for (int i = 0; i < counts.size(); i++) row.put(counts.get(i), Long.toString(v[i]));
                writeRate(row, "recall", v[1], v[0], z);
                writeRate(row, "precision", v[1], v[2], z);
            } else {
                overlap(row, v[1], v[0], v[3], v[2], z);
                // dplyr summarize() retains threshold (curve) or method/display label (fixed).
                String family = curve ? group.split() : group.method();
                families.computeIfAbsent(family, unused -> new ArrayList<>()).add(row);
            }
            rows.add(row);
        }
        families.values().forEach(GwasE2gMetrics::bonferroni);
        if (gene) {
            columns.addAll(List.of("recall","precision","recall_adjust","SE_recall","CI_recall_low","CI_recall_high",
                    "precision_adjust","SE_precision","CI_precision_low","CI_precision_high"));
        } else columns.addAll(OVERLAP_STATS);
        writeTable(target, columns, rows);
    }
}
