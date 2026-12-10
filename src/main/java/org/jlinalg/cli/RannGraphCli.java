/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

final class RannGraphCli {
    private static final String HELP = """
            rann graph --data COORDS.tsv --neighbors neighbors.tsv --max-distance D
                       [--self drop|keep] [--reciprocal collapse|keep] --out NEW
            Use a self-query of the coordinate table. Distances equal to D are retained.
            Defaults drop identity self-hits and collapse reciprocal undirected pairs.
            Distinct coincident points remain separate vertices. Kept loops contribute two to degree.
            Outputs are vertices.tsv, edges.tsv (from, to, weight) and degree.tsv in igraph format.
            """;

    private RannGraphCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("data", "neighbors", "max-distance", "self", "reciprocal", "out"));
            return VariantScoreAnalysis.execute("RANN", "graph", options, out, err, (dir, manifest, warnings) -> {
                Path data = Path.of(FollowupSupport.required(options, "data"));
                Path neighbors = Path.of(FollowupSupport.required(options, "neighbors"));
                double cutoff = Double.parseDouble(FollowupSupport.required(options, "max-distance"));
                if (!Double.isFinite(cutoff) || cutoff < 0) throw new IOException("Supply a finite nonnegative --max-distance");
                boolean dropSelf = switch (options.getOrDefault("self", "drop")) {
                    case "drop" -> true;
                    case "keep" -> false;
                    default -> throw new IOException("Use drop or keep for --self");
                };
                boolean collapse = switch (options.getOrDefault("reciprocal", "collapse")) {
                    case "collapse" -> true;
                    case "keep" -> false;
                    default -> throw new IOException("Use collapse or keep for --reciprocal");
                };
                manifest.put("data_sha256", FollowupSupport.hash(data));
                manifest.put("neighbors_sha256", FollowupSupport.hash(neighbors));
                manifest.put("max_distance_inclusive", cutoff);
                manifest.put("self", dropSelf ? "drop" : "keep");
                manifest.put("reciprocal", collapse ? "collapse" : "keep");
                var coords = RannInputs.read(data);
                Map<String,Integer> indices = new HashMap<>();
                Path vertices = dir.resolve(".input-vertices.tsv");
                Path edges = dir.resolve(".input-edges.tsv");
                try (var writer = Files.newBufferedWriter(vertices)) {
                    writer.write("name\n");
                    for (String id : coords.ids()) {
                        indices.put(id, indices.size());
                        writer.write(igraphName(id) + "\n");
                    }
                }
                try {
                    var counts = RannGraphNeighbors.write(coords, indices, neighbors, cutoff, dropSelf, collapse, edges);
                    manifest.put("query_k", counts.k);
                    manifest.put("missing_radius_results", counts.missing);
                    manifest.put("above_cutoff", counts.far);
                    manifest.put("self_hits_dropped", counts.self);
                    manifest.put("reciprocals_collapsed", counts.reciprocal);
                    var graph = IgraphConstructors.edges(edges, vertices, false, true, false, null, true, "weight", dir);
                    manifest.put("vertices", graph.vertices());
                    manifest.put("edges", graph.edges());
                    manifest.put("isolates", graph.isolates());
                    warnings.addAll(graph.warnings());
                } finally {
                    Files.deleteIfExists(edges);
                    Files.deleteIfExists(vertices);
                }
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See rann graph --help.");
            return 2;
        }
    }

    static String igraphName(String id) {
        return id.replace("\\", "\\\\");
    }
}
