/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonArray;
import com.google.gson.JsonElement;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import com.google.gson.Strictness;
import com.google.gson.stream.JsonReader;
import com.google.gson.stream.JsonToken;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.*;

/** Deserializes original Allen MapMyCells extended results without loading the cell population into memory. */
final class MapMyCellsAssignments {
    private MapMyCellsAssignments() { }
    private static final String HELP = """
        mapmycells summarize --input ORIGINAL_MAPPING.json --out NEW_DIRECTORY
        Write each cell's assignments and runner-up scores, plus counts and average confidence by taxon.
        Original cell IDs, machine labels, hierarchy order and the directly-assigned flag are preserved.
        """;
    private static final List<String> OUTPUTS = List.of("assignments.tsv", "level-summary.tsv",
            "runners-up.tsv", "cell-id-digest.txt");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of("input","out"));
            Path input = Path.of(FollowupSupport.required(opts, "input"));
            int[] status = {0};
            FollowupSupport.transaction(opts, "mapmycells-summarize", (stage, manifest) -> {
                try {
                    manifest.put("cells", write(input, stage));
                    manifest.put("analysis_status", "completed");
                } catch (IOException | IllegalArgumentException problem) {
                    for (String f : OUTPUTS) Files.deleteIfExists(stage.resolve(f));
                    boolean missing = !Files.isReadable(input);
                    status[0] = missing ? 3 : 2;
                    String action = missing ? "SKIP3. Supply a readable MapMyCells extended JSON"
                            : "FAIL2. Supply a complete extended JSON with a matching taxonomy tree and cell assignments";
                    String warning = action + ", then rerun in a new output directory. " + problem.getMessage();
                    Files.writeString(stage.resolve("WARNINGS.md"), warning + "\n");
                    manifest.put("analysis_status", missing ? "skipped" : "failed");
                    err.println(warning);
                }
            });
            if (status[0] == 0) out.println("Wrote MapMyCells summaries to " + opts.get("out"));
            return status[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See mapmycells summarize --help.");
            return 2;
        }
    }

    private record Node(String level, String id) { }
    private record Tree(List<String> levels, Map<Node,String> parents, JsonObject names, JsonObject readable) {
        static Tree parse(JsonObject tree) throws IOException {
            List<String> levels = new ArrayList<>();
            Map<Node,String> parents = new HashMap<>();
            for (var entry : array(tree, "hierarchy")) levels.add(text(entry, "taxonomic level"));
            if (levels.isEmpty() || new HashSet<>(levels).size() != levels.size())
                throw new IOException("Taxonomic hierarchy must contain distinct levels");
            for (int i = 0; i < levels.size(); i++) {
                String level = levels.get(i);
                JsonObject nodes = object(tree.get(level), "nodes for " + level);
                Set<String> expected = new HashSet<>();
                if (i > 0) {
                    for (Node n : parents.keySet()) if (n.level().equals(level)) expected.add(n.id());
                    if (!expected.equals(nodes.keySet())) throw new IOException("Taxonomy children differ from nodes in " + level);
                }
                for (var e : nodes.entrySet()) {
                    if (i == 0) parents.put(new Node(level,e.getKey()), "");
                    if (i + 1 == levels.size()) continue;
                    for (var child : array(nodes, e.getKey())) {
                        Node n = new Node(levels.get(i + 1), text(child, "child"));
                        if (parents.putIfAbsent(n, e.getKey()) != null)
                            throw new IOException("Repeated child or multiple parents for " + n);
                    }
                }
            }
            return new Tree(levels, parents, optionalObject(tree,"name_mapper"), optionalObject(tree,"hierarchy_mapper"));
        }
        String levelName(String level) throws IOException {
            return readable.has(level) ? text(readable.get(level), "level name") : level;
        }
        String label(String level, String id, String field) throws IOException {
            if (!names.has(level)) return "";
            JsonObject entries = object(names.get(level), level);
            if (!entries.has(id)) return "";
            JsonObject info = object(entries.get(id), id);
            if (!info.has(field) || info.get(field).isJsonNull()) return "";
            JsonElement val = info.get(field);
            if (field.equals("alias") && val.isJsonPrimitive() && val.getAsJsonPrimitive().isNumber()) return val.getAsString();
            return text(val, field);
        }
    }

    private static final class Summary {
        long count, direct;
        double probability, aggregate, correlation;
        void add(boolean assigned, double p, double a, double r) {
            count++;
            if (assigned) direct++;
            probability += p; aggregate += a; correlation += r;
        }
    }

    static int write(Path input, Path dest) throws IOException {
        for (String name : OUTPUTS) if (Files.exists(dest.resolve(name)))
            throw new IOException("Output already exists: " + dest.resolve(name));
        try {
            // The original may place taxonomy_tree after results. A first streaming pass resolves its ancestry.
            Tree tree;
            try (JsonReader r = open(input)) {
                JsonObject taxonomy = null;
                r.beginObject();
                while (r.hasNext()) {
                    String key = r.nextName();
                    if (!key.equals("taxonomy_tree")) { r.skipValue(); continue; }
                    if (taxonomy != null) throw new IOException("Duplicate taxonomy_tree");
                    taxonomy = object(JsonParser.parseReader(r), "taxonomy_tree");
                }
                r.endObject();
                if (r.peek() != JsonToken.END_DOCUMENT || taxonomy == null) throw new IOException("Missing taxonomy tree or trailing JSON content");
                tree = Tree.parse(taxonomy);
            }
            return writeCells(input, dest, tree);
        } catch (com.google.gson.JsonParseException | IllegalStateException | NumberFormatException e) {
            throw new IOException("Invalid original MapMyCells JSON: " + e.getMessage(), e);
        }
    }

    private static JsonReader open(Path input) throws IOException {
        JsonReader r = new JsonReader(Files.newBufferedReader(input, StandardCharsets.UTF_8));
        r.setStrictness(Strictness.STRICT);
        return r;
    }

    private static int writeCells(Path input, Path dest, Tree tree) throws IOException {
        var ids = new HashSet<String>();
        Map<Node,Summary> stats = new HashMap<>();
        boolean found = false;
        try (JsonReader r = open(input);
             var assignments = Files.newBufferedWriter(dest.resolve("assignments.tsv"));
             var runners = Files.newBufferedWriter(dest.resolve("runners-up.tsv"))) {
            row(assignments, "cell_id","level","level_name","assignment","name","alias","bootstrapping_probability",
                    "aggregate_probability","avg_correlation","directly_assigned");
            row(runners, "cell_id","level","rank","assignment","probability","correlation");
            r.beginObject();
            while (r.hasNext()) {
                if (!r.nextName().equals("results")) { r.skipValue(); continue; }
                if (found) throw new IOException("Duplicate results array");
                found = true;
                r.beginArray();
                while (r.hasNext()) {
                    JsonObject cell = object(JsonParser.parseReader(r), "mapped cell");
                    String id = text(cell.get("cell_id"), "cell_id");
                    if (!ids.add(id)) throw new IOException("Duplicate cell_id " + id);
                    String previous = "";
                    for (String level : tree.levels()) {
                        JsonObject a = object(cell.get(level), id + " " + level);
                        String assigned = text(a.get("assignment"), "assignment");
                        Node node = new Node(level, assigned);
                        if (!previous.equals(tree.parents().get(node)))
                            throw new IOException("Cell " + id + " assigned outside its taxonomy path at " + level + "/" + assigned);
                        previous = assigned;
                        boolean direct = bool(a.get("directly_assigned"), "directly_assigned");
                        double p = metric(a.get("bootstrapping_probability"), false, "bootstrapping_probability");
                        double aggregate = metric(a.get("aggregate_probability"), false, "aggregate_probability");
                        double corr = metric(a.get("avg_correlation"), true, "avg_correlation");
                        row(assignments,id,level,tree.levelName(level),assigned,tree.label(level,assigned,"name"),
                                tree.label(level,assigned,"alias"),Double.toString(p),Double.toString(aggregate),
                                Double.toString(corr),Boolean.toString(direct));
                        stats.computeIfAbsent(node, unused -> new Summary()).add(direct,p,aggregate,corr);
                        writeRunners(runners,id,tree,level,a);
                    }
                }
                r.endArray();
            }
            r.endObject();
            if (!found) throw new IOException("Missing results array");
        }
        try (var summary = Files.newBufferedWriter(dest.resolve("level-summary.tsv"))) {
            row(summary,"level","level_name","assignment","name","alias","cells","directly_assigned_cells",
                    "inferred_cells","mean_bootstrapping_probability","mean_aggregate_probability","mean_avg_correlation");
            for (String level : tree.levels()) {
                List<Node> order = stats.keySet().stream().filter(n -> n.level().equals(level))
                        .sorted(Comparator.comparing(Node::id)).toList();
                for (Node n : order) {
                    Summary s = stats.get(n);
                    row(summary,level,tree.levelName(level),n.id(),tree.label(level,n.id(),"name"),tree.label(level,n.id(),"alias"),
                            Long.toString(s.count), Long.toString(s.direct), Long.toString(s.count-s.direct),
                            Double.toString(s.probability/s.count),Double.toString(s.aggregate/s.count),
                            Double.toString(s.correlation/s.count));
                }
            }
        }
        writeIdDigest(ids, dest.resolve("cell-id-digest.txt"));
        return ids.size();
    }

    private static void writeRunners(BufferedWriter w, String cell, Tree tree, String level, JsonObject node) throws IOException {
        if (!node.has("runner_up_assignment") && !node.has("runner_up_probability") && !node.has("runner_up_correlation")) return;
        JsonArray names = array(node,"runner_up_assignment"), probs = array(node,"runner_up_probability"),
                corrs = array(node,"runner_up_correlation");
        if (names.size() != probs.size() || names.size() != corrs.size()) throw new IOException("Runner-up lengths differ for " + cell + " at " + level);
        for (int i = 0; i < names.size(); i++) {
            String id = text(names.get(i), "runner-up assignment");
            if (!tree.parents().containsKey(new Node(level,id))) throw new IOException("Unknown runner-up " + id + " at " + level);
            row(w,cell,level,Integer.toString(i+1),id,Double.toString(metric(probs.get(i),false,"runner-up probability")),
                    Double.toString(metric(corrs.get(i),true,"runner-up correlation")));
        }
    }

    private static void writeIdDigest(Set<String> ids, Path target) throws IOException {
        try {
            var md = MessageDigest.getInstance("SHA-256");
            var bytes = ids.stream().map(s -> s.getBytes(StandardCharsets.UTF_8)).sorted(Arrays::compareUnsigned).toList();
            ByteBuffer length = ByteBuffer.allocate(Long.BYTES);
            for (byte[] id : bytes) {
                md.update(length.putLong(0,id.length).array());
                md.update(id);
            }
            Files.writeString(target, HexFormat.of().formatHex(md.digest()) + "\n");
        } catch (NoSuchAlgorithmException impossible) { throw new AssertionError(impossible); }
    }

    private static JsonObject object(JsonElement e, String label) throws IOException {
        if (e == null || !e.isJsonObject()) throw new IOException("Expected JSON object for " + label);
        return e.getAsJsonObject();
    }

    private static JsonObject optionalObject(JsonObject o, String key) throws IOException {
        return o.has(key) ? object(o.get(key),key) : new JsonObject();
    }

    private static JsonArray array(JsonObject o, String key) throws IOException {
        JsonElement e = o.get(key);
        if (e == null || !e.isJsonArray()) throw new IOException("Expected JSON array for " + key);
        return e.getAsJsonArray();
    }

    private static String text(JsonElement e, String key) throws IOException {
        if (e == null || !e.isJsonPrimitive() || !e.getAsJsonPrimitive().isString() || e.getAsString().isEmpty())
            throw new IOException("Expected nonempty text for " + key);
        return e.getAsString();
    }

    private static boolean bool(JsonElement e, String key) throws IOException {
        if (e == null || !e.isJsonPrimitive() || !e.getAsJsonPrimitive().isBoolean()) throw new IOException("Expected boolean " + key);
        return e.getAsBoolean();
    }

    private static double metric(JsonElement e, boolean correlation, String key) throws IOException {
        if (e == null || !e.isJsonPrimitive() || !e.getAsJsonPrimitive().isNumber()) throw new IOException("Expected numeric " + key);
        double v = e.getAsDouble();
        // Pearson correlations from the original float32 matrix product can differ from ±1 by roundoff.
        if (!Double.isFinite(v) || v < (correlation ? -1.000001 : 0) || v > (correlation ? 1.000001 : 1))
            throw new IOException("Out-of-range " + key + ": " + v);
        return v;
    }

    private static void row(BufferedWriter w, String... fields) throws IOException {
        FollowupSupport.row(w, fields);
    }
}
