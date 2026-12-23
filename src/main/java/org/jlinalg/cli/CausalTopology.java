/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Check CORNETO's private augmented layout before using it to index solver variables. */
final class CausalTopology {
    record Edge(int from, int to, int sign) {}

    final List<String> vertices;
    final List<Edge> edges;

    private CausalTopology(List<String> vertices, List<Edge> edges) {
        this.vertices = List.copyOf(vertices);
        this.edges = List.copyOf(edges);
    }

    static CausalTopology read(Path dir, Map<List<String>, Integer> network, Map<String, Double> inputs,
                               Map<String, Double> outputs) throws IOException {
        // Graph.prune keeps the directed forward/backward intersection, including
        // every edge induced by it. A retained edge need not carry a signal.
        Set<String> keep = reach(network.keySet(), inputs.keySet(), false);
        keep.retainAll(reach(network.keySet(), outputs.keySet(), true));
        if (inputs.isEmpty() || outputs.isEmpty() || !Collections.disjoint(inputs.keySet(), outputs.keySet())
                || !keep.containsAll(inputs.keySet()) || !keep.containsAll(outputs.keySet()))
            throw new IOException("Check input and output reachability before accepting the solver layout");

        var order = new HashMap<String, Integer>();
        int group = 0;
        for (var pair : network.keySet()) {
            for (String name : pair) if (keep.contains(name)) order.putIfAbsent(name, group);
            group++;
        }
        var vertices = new ArrayList<String>();
        var index = new HashMap<String, Integer>();
        try (var table = open(dir.resolve("vertices.tsv"), "node")) {
            if (!table.getHeaderNames().equals(List.of("node")))
                throw new IOException("Unexpected solver vertex header");
            int previous = -1;
            for (var row : table) {
                String name = field(row, "node");
                int i = vertices.size();
                if (index.putIfAbsent(name, i) != null)
                    throw new IOException("Duplicate solver vertex at index " + i);
                if (i < keep.size()) {
                    // _add_edge iterates a set, so endpoints first seen together may
                    // appear in either order. Pruning preserves their original order.
                    Integer position = order.get(name);
                    if (position == null || position < previous)
                        throw new IOException("Unexpected retained vertex or order at index " + i);
                    previous = position;
                } else {
                    boolean valid = switch (i - keep.size()) {
                        case 0, 1 -> name.equals("_s") || name.equals("_pert_c0");
                        case 2 -> name.equals("_meas_c0");
                        case 3 -> name.equals("_t");
                        default -> false;
                    };
                    if (!valid) throw new IOException("Unexpected artificial vertex at index " + i);
                }
                vertices.add(name);
            }
        }
        if (vertices.size() != keep.size() + 4)
            throw new IOException("Incomplete solver vertex layout");

        var remaining = new HashSet<Edge>();
        for (var entry : network.entrySet()) {
            var pair = entry.getKey();
            if (keep.contains(pair.get(0)) && keep.contains(pair.get(1)))
                remaining.add(new Edge(index.get(pair.get(0)), index.get(pair.get(1)), entry.getValue()));
        }
        // create_flow_graph appends input and output edges in the score tables' order.
        int source = index.get("_s"), pert = index.get("_pert_c0");
        int meas = index.get("_meas_c0"), target = index.get("_t");
        var extra = new ArrayDeque<Edge>();
        extra.add(new Edge(source, pert, 1));
        for (var entry : inputs.entrySet())
            extra.add(new Edge(pert, index.get(entry.getKey()), direction(entry.getValue())));
        for (var entry : outputs.entrySet())
            extra.add(new Edge(index.get(entry.getKey()), meas, direction(entry.getValue())));
        extra.add(new Edge(meas, target, 1));
        extra.add(new Edge(-1, source, 0));
        extra.add(new Edge(target, -1, 0));

        var edges = new ArrayList<Edge>();
        try (var table = open(dir.resolve("edges.tsv"), "source", "target", "sign")) {
            if (!table.getHeaderNames().equals(List.of("source", "target", "sign")))
                throw new IOException("Unexpected solver edge header");
            for (var row : table) {
                double sign = number(field(row, "sign"), "edge sign");
                if (sign != 0 && Math.abs(sign) != 1)
                    throw new IOException("Invalid solver edge sign at index " + edges.size());
                var edge = new Edge(endpoint(index, row.get("source")), endpoint(index, row.get("target")), (int) sign);
                // subgraph iterates a set of prior edges. Verify signed membership
                // exactly once and retain that actual order for seeded coefficients.
                if (remaining.isEmpty() ? !edge.equals(extra.poll()) : !remaining.remove(edge))
                    throw new IOException("Unexpected signed solver edge or order at index " + edges.size());
                edges.add(edge);
            }
        }
        if (!remaining.isEmpty() || !extra.isEmpty()) throw new IOException("Incomplete solver edge layout");
        return new CausalTopology(vertices, edges);
    }

    private static int endpoint(Map<String, Integer> index, String name) throws IOException {
        if (name.isEmpty()) return -1;
        Integer value = index.get(name);
        if (value == null) throw new IOException("Unknown solver edge endpoint");
        return value;
    }

    private static int direction(double score) throws IOException {
        if (!Double.isFinite(score) || score == 0) throw new IOException("Require nonzero finite measured scores");
        return score > 0 ? 1 : -1;
    }

    private static Set<String> reach(Set<List<String>> network, Set<String> seeds, boolean reverse) {
        var next = new HashMap<String, List<String>>();
        int start = reverse ? 1 : 0;
        for (var pair : network)
            next.computeIfAbsent(pair.get(start), k -> new ArrayList<>()).add(pair.get(1-start));
        var seen = new HashSet<>(seeds);
        var queue = new ArrayDeque<>(seeds);
        while (!queue.isEmpty()) {
            for (String v : next.getOrDefault(queue.remove(), List.of())) if (seen.add(v)) queue.add(v);
        }
        return seen;
    }
}
