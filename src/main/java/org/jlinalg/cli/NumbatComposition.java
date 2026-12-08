/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;

/** Within-cluster clone proportions used in the P117 human adrenal atlas. */
final class NumbatComposition {
    private NumbatComposition() {}

    private record Cluster(String embedding, String name) {}
    private record Cell(String embedding, String id) {}

    private static boolean missing(String value) {
        return value.isEmpty() || value.equals(".") || value.equalsIgnoreCase("NA");
    }

    private static long count(String value, int line) throws IOException {
        if (missing(value)) return -1;
        try {
            long result = Long.parseLong(value);
            if (result >= 0) return result;
        } catch (NumberFormatException ignored) {
            // The diagnostic below covers both malformed and negative counts.
        }
        throw new IOException("Expected a nonnegative whole cell count or NA on line " + line);
    }

    private static int cloneIndex(String label, int line) throws IOException {
        if (missing(label)) return 2;
        return switch (label.toLowerCase(Locale.ROOT)) {
            case "normal", "1" -> 0;
            case "aberrant", "2" -> 1;
            case "other" -> 2;
            default -> throw new IOException("Unknown P117 clone label on line " + line
                    + ". Supply normal/1, aberrant/2 or other.");
        };
    }

    static void run(Map<String,String> options, Path work, Map<String,Object> metadata,
                    List<String> warnings) throws Exception {
        Path input = ExpansionHunterCli.input(options, "input", metadata);
        var groups = new LinkedHashMap<Cluster,long[]>();
        var seen = new HashSet<Cell>();
        int skipped = 0;
        try (var reader = FollowupSupport.textReader(input)) {
            String line = reader.readLine();
            if (line == null) throw new IOException("Empty clone composition table.");
            String[] header = line.split("\t", -1);
            var columns = new LinkedHashMap<String,Integer>();
            for (int i = 0; i < header.length; i++) {
                String name = header[i].strip();
                if (columns.put(name, i) != null) throw new IOException("Duplicate column " + name);
            }
            boolean cells = columns.keySet().containsAll(List.of("cell", "clone"));
            boolean counts = columns.keySet().containsAll(List.of("normal", "aberrant", "other"));
            if (cells == counts || !columns.keySet().containsAll(List.of("embedding", "cluster")))
                throw new IOException("Supply embedding, cluster and either cell/clone or normal/aberrant/other.");
            metadata.put("composition_input", cells ? "cells" : "counts");
            int number = 1;
            while ((line = reader.readLine()) != null) {
                number++;
                if (line.isBlank()) continue;
                String[] fields = line.split("\t", -1);
                if (fields.length != header.length) throw new IOException("Unexpected field count on line " + number);
                String embedding = fields[columns.get("embedding")].strip();
                String cluster = fields[columns.get("cluster")].strip();
                if (missing(embedding)) throw new IOException("Missing embedding on line " + number);
                var key = new Cluster(embedding, cluster);
                if (cells) {
                    String cell = fields[columns.get("cell")].strip();
                    if (missing(cell)) throw new IOException("Missing cell ID on line " + number);
                    if (!seen.add(new Cell(embedding, cell)))
                        throw new IOException("Duplicate cell ID within embedding on line " + number);
                    int category = cloneIndex(fields[columns.get("clone")].strip(), number);
                    if (missing(cluster)) {
                        skipped++;
                        continue;
                    }
                    groups.computeIfAbsent(key, k -> new long[3])[category]++;
                } else {
                    if (missing(cluster)) throw new IOException("Missing cluster on line " + number);
                    long[] values = {count(fields[columns.get("normal")].strip(), number),
                            count(fields[columns.get("aberrant")].strip(), number),
                            count(fields[columns.get("other")].strip(), number)};
                    if (groups.putIfAbsent(key, values) != null)
                        throw new IOException("Duplicate embedding and cluster on line " + number);
                }
            }
        }

        int empty = 0;
        int incomplete = 0;
        try (var out = VariantScoreAnalysis.output(work, "composition.tsv", "embedding", "cluster",
                "normal", "aberrant", "other", "total", "normal_fraction", "aberrant_fraction",
                "other_fraction", "status")) {
            for (var entry : groups.entrySet()) {
                Cluster key = entry.getKey();
                long[] n = entry.getValue();
                if (n[0] < 0 || n[1] < 0 || n[2] < 0) {
                    incomplete++;
                    out.printRecord(key.embedding, key.name, n[0] < 0 ? "NA" : n[0],
                            n[1] < 0 ? "NA" : n[1], n[2] < 0 ? "NA" : n[2], "NA", "NA", "NA", "NA", "incomplete");
                } else {
                    long total = Math.addExact(Math.addExact(n[0], n[1]), n[2]);
                    if (total == 0) empty++;
                    out.printRecord(key.embedding, key.name, n[0], n[1], n[2], total,
                            total == 0 ? "NA" : (double)n[0] / total,
                            total == 0 ? "NA" : (double)n[1] / total,
                            total == 0 ? "NA" : (double)n[2] / total, total == 0 ? "empty" : "complete");
                }
            }
        }
        metadata.put("clusters", groups.size());
        metadata.put("cells_without_cluster", skipped);
        if (skipped > 0) warnings.add(skipped + " cells lacked a cluster and were excluded. Check their annotations.");
        if (empty > 0) warnings.add(empty + " clusters had zero cells. Their fractions are undefined.");
        if (incomplete > 0) warnings.add(incomplete + " clusters had missing counts. Supply all three counts to calculate fractions.");
        if (groups.isEmpty()) warnings.add("No labelled clusters were available. Check the input rows and cluster annotations.");
    }
}
