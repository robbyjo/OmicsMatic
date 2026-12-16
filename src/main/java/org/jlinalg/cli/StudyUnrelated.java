/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Exact maximum-size unrelated set for a supplied graph of pairwise estimates. */
final class StudyUnrelated {
    private StudyUnrelated() {}

    private record State(BitSet available, BitSet selected) {}

    // Including an isolated vertex or a leaf always preserves at least one optimum.
    // At higher degree, search both cases. No approximation is returned on timeout.
    static BitSet solve(int[][] neighbors, long[] budget) throws IOException {
        int n = neighbors.length;
        BitSet best = new BitSet(n);
        BitSet all = new BitSet(n);
        all.set(0,n);
        var stack = new ArrayDeque<State>();
        stack.push(new State(all,new BitSet(n)));
        while (!stack.isEmpty()) {
            if (--budget[0] < 0)
                throw new IOException("Exact search exhausted --max-states. Increase it or check the relationship graph");
            State current = stack.pop();
            BitSet left = current.available(), kept = current.selected();
            while (!left.isEmpty() && left.cardinality() + kept.cardinality() > best.cardinality()) {
                int vertex = -1, max = -1;
                for (int i = left.nextSetBit(0); i >= 0; i = left.nextSetBit(i+1)) {
                    int degree = 0;
                    for (int j : neighbors[i]) if (left.get(j)) degree++;
                    if (degree <= 1) {
                        vertex = i;
                        max = degree;
                        break;
                    }
                    if (degree > max) {
                        vertex = i;
                        max = degree;
                    }
                }
                left.clear(vertex);
                if (max > 1) stack.push(new State((BitSet) left.clone(), (BitSet) kept.clone()));
                kept.set(vertex);
                for (int j : neighbors[vertex]) left.clear(j);
            }
            if (kept.cardinality() > best.cardinality()) best = kept;
        }
        return best;
    }

    static void run(Path path, Path dir, Map<String,String> opts, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        var roster = input(opts, "roster");
        manifest.put("roster_sha256", roster.sha256());
        boolean degree = opts.containsKey("degree");
        if (degree == opts.containsKey("threshold"))
            throw new IOException("Specify --degree for relationship degrees or --threshold for relatedness estimates");
        int limit = positive(opts.getOrDefault("max-states","1000000"), "max-states");
        double cutoff = degree ? positive(opts.get("degree"), "degree") : number(opts.get("threshold"), "threshold");
        String measure = degree ? "degree" : "relatedness";
        manifest.put("edge_rule", measure + (degree ? " <= " : " > ") + cutoff);
        var graph = new TreeMap<String,Set<String>>();
        try (var ids = open(roster.path(), "id")) {
            for (var row : ids) {
                String id = field(row, "id");
                if (id.matches("(?s).*[\t\r\n].*") || graph.putIfAbsent(id,new HashSet<>()) != null)
                    throw new IOException("Invalid or repeated roster ID at row " + row.getRecordNumber());
            }
        }
        if (graph.isEmpty()) throw new IOException("Empty roster");
        long pairs = 0, edges = 0;
        try (var table = open(path, "id1", "id2", measure)) {
            for (var row : table) {
                String a = field(row, "id1"), b = field(row, "id2");
                if (a.equals(b) || !graph.containsKey(a) || !graph.containsKey(b))
                    throw new IOException("Self-pair or unknown roster member at row " + row.getRecordNumber());
                double value = number(field(row, measure), measure);
                if (degree && (value < 0 || value != Math.rint(value)))
                    throw new IOException("Expected nonnegative integer relationship degrees");
                pairs++;
                if (degree ? value <= cutoff : value > cutoff) {
                    if (graph.get(a).add(b)) {
                        graph.get(b).add(a);
                        edges++;
                    }
                }
            }
        }
        warnings.add("Unlisted pairs are assumed unrelated. Any qualifying record creates an edge. "
                + "Multiple maximum sets can exist. Ties use sorted IDs and search order.");
        if (edges == 0) warnings.add("No pairs meet the exclusion rule. Verify pair coverage and the threshold scale.");
        var visited = new HashSet<String>();
        var selected = new HashSet<String>();
        long[] remaining = {limit};
        int networks = 0;
        try (var groups = Files.newBufferedWriter(dir.resolve("components.tsv"))) {
            groups.write("component\tmembers\tselected\n");
            for (String first : graph.keySet()) {
                if (!visited.add(first)) continue;
                var nodes = new ArrayList<String>();
                nodes.add(first);
                for (int i = 0; i < nodes.size(); i++)
                    for (String other : graph.get(nodes.get(i))) if (visited.add(other)) nodes.add(other);
                if (nodes.size() == 1) {
                    selected.add(first);
                    continue;
                }
                Collections.sort(nodes);
                var index = new HashMap<String,Integer>();
                for (int i = 0; i < nodes.size(); i++) index.put(nodes.get(i), i);
                int[][] adjacent = new int[nodes.size()][];
                for (int i = 0; i < nodes.size(); i++)
                    adjacent[i] = graph.get(nodes.get(i)).stream().mapToInt(index::get).toArray();
                var chosen = solve(adjacent, remaining);
                for (int i = chosen.nextSetBit(0); i >= 0; i = chosen.nextSetBit(i+1)) selected.add(nodes.get(i));
                groups.write(++networks + "\t" + nodes.size() + "\t" + chosen.cardinality() + "\n");
            }
        }
        roster.check();
        manifest.put("roster_size", graph.size());
        manifest.put("pairs_read", pairs);
        manifest.put("exclusion_edges", edges);
        manifest.put("nontrivial_components", networks);
        manifest.put("states_searched", limit - remaining[0]);
        manifest.put("selected", selected.size());
        try (var results = Files.newBufferedWriter(dir.resolve("results.tsv"))) {
            results.write("id\tselected\texclusion_degree\n");
            for (var node : graph.entrySet()) {
                boolean include = selected.contains(node.getKey());
                if (include && !Collections.disjoint(selected, node.getValue()))
                    throw new IOException("Internal selection error. Discard the result.");
                results.write(node.getKey() + "\t" + include + "\t" + node.getValue().size() + "\n");
            }
        }
    }
}
