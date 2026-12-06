/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.stream.JsonWriter;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Prepares OmniPath intercell-network rows using the expression-aware complex rules in Squidpy. */
final class OmniPathLigrec {
    private OmniPathLigrec() { }
    private record Pair(String source, String target) { }

    static void run(Map<String,String> opts, Path stage, Map<String,Object> report) throws IOException {
        boolean all = switch (opts.getOrDefault("complex-policy", "min")) {
            case "min" -> false;
            case "all" -> true;
            default -> throw new IllegalArgumentException("--complex-policy must be min or all");
        };
        if (opts.containsKey("gene-means") == opts.containsKey("expression"))
            throw new IllegalArgumentException("Supply exactly one of --gene-means and --expression");
        Map<String,Double> means = readMeans(opts, report);
        Set<Pair> original = new HashSet<>(), emitted = new HashSet<>();
        int rows = 0, missingSymbols = 0;
        try (var table = new OmniPathTable(Path.of(FollowupSupport.required(opts,"network")));
             BufferedWriter pairs = Files.newBufferedWriter(stage.resolve("pairs.tsv"));
             JsonWriter squidpy = new JsonWriter(Files.newBufferedWriter(stage.resolve("squidpy-interactions.json")));
             BufferedWriter evidence = Files.newBufferedWriter(stage.resolve("pair-evidence.tsv"))) {
            int src = table.column("genesymbol_intercell_source"), tgt = table.column("genesymbol_intercell_target");
            table.column("source");
            table.column("target");
            FollowupSupport.row(pairs,new String[]{"source","target"});
            var header = new ArrayList<>(List.of("source","target","network_row"));
            for (String field : table.header()) header.add("network_" + field);
            FollowupSupport.row(evidence,header.toArray(String[]::new));
            squidpy.beginObject().name("columns").beginArray().value("source").value("target").endArray();
            squidpy.name("rows").beginArray();
            String[] row;
            while ((row = table.next()) != null) {
                rows++;
                String s = symbol(row[src]), t = symbol(row[tgt]);
                if (s.isEmpty() || t.isEmpty()) { missingSymbols++; continue; }
                if (!original.add(new Pair(s,t))) continue;
                for (String left : members(s,means,all)) {
                    for (String right : members(t,means,all)) {
                        if (!emitted.add(new Pair(left,right))) continue;
                        FollowupSupport.row(pairs,new String[]{left,right});
                        squidpy.beginArray().value(left).value(right).endArray();
                        var data = new String[row.length+3];
                        data[0] = left;
                        data[1] = right;
                        data[2] = Integer.toString(rows);
                        System.arraycopy(row,0,data,3,row.length);
                        FollowupSupport.row(evidence,data);
                    }
                }
            }
            squidpy.endArray().name("provenance").beginObject();
            squidpy.name("resource").value("OmniPath");
            squidpy.name("complex_policy").value(all ? "all" : "min");
            squidpy.name("source_evidence").value("pair-evidence.tsv");
            squidpy.name("input_sha256");
            new com.google.gson.Gson().toJson(report.get("input_sha256"), Map.class, squidpy);
            squidpy.endObject().endObject();
        }
        if (emitted.isEmpty())
            throw new IOException("After filtering by the supplied genes, no interactions remain. Check species, gene symbols and the intercell annotations");
        report.put("network_rows", rows);
        report.put("rows_missing_an_intercell_symbol", missingSymbols);
        report.put("distinct_original_symbol_pairs", original.size());
        report.put("prepared_pairs", emitted.size());
        report.put("complex_policy", all ? "all" : "min");
    }

    private static String symbol(String text) {
        // The upstream adapter strips the case-sensitive prefix before uppercasing.
        return (text.startsWith("COMPLEX:") ? text.substring(8) : text).toUpperCase(Locale.ROOT);
    }

    private static List<String> members(String entry, Map<String,Double> means, boolean all) {
        List<String> present = new ArrayList<>();
        String min = null;
        for (String gene : entry.split("_",-1)) {
            if (!means.containsKey(gene)) continue;
            if (all) present.add(gene);
            else if (min == null || means.get(gene) < means.get(min)) min = gene;
        }
        return all || min == null ? present : List.of(min);
    }

    private static Map<String,Double> readMeans(Map<String,String> opts, Map<String,Object> report) throws IOException {
        boolean matrix = opts.containsKey("expression");
        Path path = Path.of(FollowupSupport.required(opts, matrix ? "expression" : "gene-means"));
        Map<String,Double> means = new LinkedHashMap<>();
        int duplicates = 0;
        try (var table = new OmniPathTable(path)) {
            int gene = table.column("gene");
            int value = matrix ? -1 : table.column("mean_expression");
            if (matrix && table.header().size() < 2) throw new IOException("Expression matrix needs at least one cell column");
            String[] row;
            while ((row = table.next()) != null) {
                if (row[gene].isEmpty()) throw new IOException("Empty feature identifier in " + path);
                String id = row[gene].toUpperCase(Locale.ROOT);
                if (means.containsKey(id)) { duplicates++; continue; }
                double mean;
                if (matrix) {
                    double sum = 0;
                    for (int i = 0; i < row.length; i++)
                        if (i != gene) sum += FollowupSupport.finite(row[i], id + " expression");
                    mean = sum / (row.length - 1);
                    if (!Double.isFinite(mean)) throw new IOException("Nonfinite expression mean for " + id);
                } else {
                    mean = FollowupSupport.finite(row[value], id + " mean expression");
                }
                means.put(id, mean);
            }
        }
        report.put("distinct_query_genes", means.size());
        report.put("duplicate_query_genes_removed", duplicates);
        return means;
    }
}
