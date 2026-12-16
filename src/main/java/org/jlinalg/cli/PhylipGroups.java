/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.phylogeny.NewickTree;
import java.io.IOException;
import java.util.*;

/** Count rooted clades or unrooted edge splits oriented away from the selected outgroup. */
final class PhylipGroups {
    static final class Group {
        final BitSet taxa;
        double weight;
        boolean included;
        String reason = "below_threshold";
        Group(BitSet taxa) { this.taxa = taxa; }
    }
    private Group[] slots = new Group[32767];
    private final Map<BitSet,Group> distinct = new LinkedHashMap<>();

    private static final class Visit {
        final int id;
        final List<Integer> neighbours;
        final BitSet tips = new BitSet();
        int cursor, remaining;
        Visit(int id, int from, List<List<Integer>> graph) {
            this.id = id;
            neighbours = graph.get(id);
            cursor = from < 0 ? 0 : neighbours.indexOf(from) + 1;
            remaining = neighbours.size() - (from < 0 ? 0 : 1);
        }
        int child() {
            --remaining;
            if (cursor == neighbours.size()) cursor = 0;
            return neighbours.get(cursor++);
        }
    }

    void observe(NewickTree tree, Map<String,Integer> roster, int outgroup, double weight) throws IOException {
        var graph = new ArrayList<List<Integer>>(tree.nodes().size());
        int outTip = -1, start = -1, from = -1;
        int[] parentAfterCollapse = new int[tree.nodes().size()];
        for (var node : tree.nodes()) {
            graph.add(new ArrayList<>());
            int parent = node.parent() < 0 ? -1 : parentAfterCollapse[node.parent()];
            if (node.children().size() == 1) {
                // cons.c:accumulate contributes no set for this unary vertex.
                parentAfterCollapse[node.id()] = parent;
                continue;
            }
            parentAfterCollapse[node.id()] = node.id();
            if (parent >= 0) {
                graph.get(node.id()).add(parent);
                graph.get(parent).add(node.id());
            } else start = node.id();
            if (node.isLeaf() && roster.get(node.label()) == outgroup) outTip = node.id();
        }
        if (outgroup >= 0) {
            // Suppress the degree-two input root. Other vertices retain their circular
            // order, parent followed by input children, when entered from a new edge.
            var children = graph.get(start);
            if (children.size() == 2) {
                int a = children.get(0), b = children.get(1);
                graph.get(a).set(graph.get(a).indexOf(start), b);
                graph.get(b).set(graph.get(b).indexOf(start), a);
            }
            var tip = new BitSet(); tip.set(outgroup); add(tip, weight);
            start = graph.get(outTip).get(0);
            from = outTip;
        }
        var stack = new ArrayDeque<Visit>();
        stack.push(new Visit(start, from, graph));
        while (!stack.isEmpty()) {
            Visit current = stack.peek();
            if (current.remaining > 0) {
                stack.push(new Visit(current.child(), current.id, graph));
                continue;
            }
            stack.pop();
            var node = tree.nodes().get(current.id);
            if (node.isLeaf()) current.tips.set(roster.get(node.label()));
            if (!stack.isEmpty() || outgroup >= 0) add(current.tips, weight);
            if (!stack.isEmpty()) stack.peek().tips.or(current.tips);
        }
    }

    private void add(BitSet bits, double weight) {
        var found = distinct.get(bits);
        if (found == null) {
            if (distinct.size() == slots.length) {
                slots = new Group[Math.multiplyExact(slots.length, 2)];
                for (Group old : distinct.values()) insert(old);
            }
            found = new Group(bits);
            insert(found);
            distinct.put(bits, found);
        }
        found.weight += weight;
    }

    private void insert(Group entry) {
        // The v3.697 set hash uses nonnegative 31-bit words and linear probing.
        double sum = 0, multiplier = (Math.sqrt(5.0) - 1) / 2;
        int start = 0, word = 0;
        for (int i = entry.taxa.nextSetBit(0); i >= 0; i = entry.taxa.nextSetBit(i + 1)) {
            if (i / 31 != start) {
                sum += word * multiplier;
                start = i / 31; word = 0;
            }
            word |= 1 << (i % 31);
        }
        sum += word * multiplier;
        int slot = (int) (slots.length * (sum - Math.floor(sum)));
        while (slots[slot] != null) if (++slot == slots.length) slot = 0;
        slots[slot] = entry;
    }

    List<Group> select(String method, double cutoff, double total) throws IOException {
        var candidates = new ArrayList<Group>();
        boolean gap = false;
        for (int i = 0; i < slots.length; i++) {
            Group g = slots[i];
            boolean eligible = g != null && switch (method) {
                case "strict" -> g.weight == total;
                case "majority" -> 2 * g.weight > total;
                case "threshold" -> g.weight > cutoff * total;
                default -> true;
            };
            if (!eligible) {
                gap = true;
            } else if (gap && i == slots.length - 1) {
                // The final slot is excluded by the j < maxgrp bound in cons.c:compress.
                g.reason = "original_last_hash_slot";
                if (g.taxa.cardinality() == 1) throw new IOException("PHYLIP's final hash slot would remove a terminal taxon; reorder the first tree");
            } else {
                candidates.add(g);
            }
        }
        if (!method.equals("strict")) {
            // Equal weights retain PHYLIP's order under its sequence of Shell gaps.
            for (int stride = candidates.size() / 2; stride > 0; stride /= 2) {
                for (int j = stride; j < candidates.size(); j++) {
                    Group next = candidates.get(j);
                    int k = j;
                    while (k >= stride && candidates.get(k - stride).weight < next.weight) {
                        candidates.set(k, candidates.get(k - stride));
                        k -= stride;
                    }
                    candidates.set(k, next);
                }
            }
        }
        var kept = new ArrayList<Group>();
        for (Group g : candidates) {
            if (g.weight == 0) {
                g.reason = "zero_weight";
                continue;
            }
            Group conflict = null;
            for (Group previous : kept) {
                if (g.taxa.intersects(previous.taxa) && !subset(g.taxa, previous.taxa) && !subset(previous.taxa, g.taxa)) {
                    conflict = previous;
                    break;
                }
            }
            if (conflict == null) {
                g.included = true;
                g.reason = "included";
                kept.add(g);
            } else {
                g.reason = conflict.weight == g.weight ? "incompatible_equal_weight" : "incompatible_higher_weight";
            }
        }
        return List.copyOf(distinct.values());
    }

    static boolean subset(BitSet a, BitSet b) {
        for (int i = a.nextSetBit(0); i >= 0; i = a.nextSetBit(i + 1))
            if (!b.get(i)) return false;
        return true;
    }
}
