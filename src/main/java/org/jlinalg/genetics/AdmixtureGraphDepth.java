/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** The ADMIXTOOLS2 maximum number of admixture events along a root-to-population path. */
public final class AdmixtureGraphDepth {
    private AdmixtureGraphDepth() {}

    public record Edge(String from, String to) {
        public Edge {
            if (!identifier(from) || !identifier(to)) {
                throw new IllegalArgumentException("Each edge requires two nonempty node identifiers");
            }
        }

        private static boolean identifier(String value) {
            return value != null && !value.isBlank() && value.chars().noneMatch(Character::isISOControl);
        }
    }

    /**
     * Counts every vertex of in-degree greater than one on a path, including the terminal vertex.
     * The maximum over incoming paths can be propagated in topological order in O(V + E).
     * Returns leaves in their first appearance order in the edge list.
     */
    public static Map<String, Integer> forLeaves(List<Edge> edges) {
        var children = new LinkedHashMap<String, List<String>>();
        var incoming = new HashMap<String, Integer>();
        for (Edge edge : edges) {
            children.computeIfAbsent(edge.from(), k -> new ArrayList<>()).add(edge.to());
            children.computeIfAbsent(edge.to(), k -> new ArrayList<>());
            incoming.merge(edge.to(), 1, Integer::sum);
        }

        var roots = children.keySet().stream().filter(n -> !incoming.containsKey(n)).toList();
        if (roots.size() != 1) {
            throw new IllegalArgumentException("Expected one graph root, found " + roots.size());
        }
        var ready = new ArrayDeque<>(roots);
        var outstanding = new HashMap<>(incoming);
        var depth = new HashMap<String, Integer>();
        depth.put(roots.get(0), 0);
        int visited = 0;
        while (!ready.isEmpty()) {
            String parent = ready.remove();
            visited++;
            for (String child : children.get(parent)) {
                int throughParent = depth.get(parent) + (incoming.get(child) > 1 ? 1 : 0);
                depth.merge(child, throughParent, Math::max);
                if (outstanding.merge(child, -1, Integer::sum) == 0) {
                    ready.add(child);
                }
            }
        }
        if (visited != children.size()) {
            throw new IllegalArgumentException("The graph contains a directed cycle");
        }
        var leaves = new LinkedHashMap<String, Integer>();
        children.forEach((node, downstream) -> {
            if (downstream.isEmpty()) {
                leaves.put(node, depth.get(node));
            }
        });
        return Collections.unmodifiableMap(leaves);
    }
}
