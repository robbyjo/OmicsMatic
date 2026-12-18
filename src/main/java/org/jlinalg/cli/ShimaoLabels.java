/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.BitSet;
import java.util.List;
import java.util.TreeMap;

/**
 * Reviews literal haplogroup labels on a fixed, unrooted Shimao tree.
 * Labels have equal change costs, with null denoting an unobserved label.
 * Neither punctuation nor shared prefixes imply any relationship here.
 */
final class ShimaoLabels {
    record Review(int changes, List<Tip> tips, List<Group> groups) {}
    // Optimal states refer to the adjacent node when this tip's label is withheld.
    // A penalty of -1 means the tip is unlabelled or its label has no other copy.
    record Tip(int index, List<String> optimal, int penalty, int otherCopies) {}
    // Binary membership changes and minimum known-label errors on one side of a single edge.
    record Group(String label, int size, int changes, int splitError) {}

    private final int n;
    private final int[] order, left, right;

    static Review review(int[][] neighbors, String[] labels) {
        if (labels == null) throw new IllegalArgumentException("Missing tip labels.");
        return new ShimaoLabels(neighbors, labels.length).review(labels);
    }

    // Orient the tree away from tip 0 for traversal only. The first edge
    // joins tip 0 to order[1]. Every internal node then has two children.
    private ShimaoLabels(int[][] tree, int n) {
        if (tree == null || n < 3 || tree.length != 2L * n - 2)
            throw new IllegalArgumentException("Expected an unrooted binary tree with at least three tips.");
        this.n = n;
        for (int u = 0; u < tree.length; u++) {
            if (tree[u] == null || tree[u].length != (u < n ? 1 : 3))
                throw new IllegalArgumentException("Wrong degree at node " + u);
        }
        order = new int[tree.length];
        left = new int[tree.length];
        right = new int[tree.length];
        boolean[] seen = new boolean[tree.length];
        int[] parent = new int[tree.length];
        seen[0] = true;
        parent[0] = -1;
        int count = 1;
        for (int i = 0; i < count; i++) {
            int u = order[i], children = 0, returns = 0;
            for (int v : tree[u]) {
                if (v < 0 || v >= tree.length) throw new IllegalArgumentException("Invalid node " + v);
                if (v == parent[u]) {
                    returns++;
                    continue;
                }
                if (seen[v]) throw new IllegalArgumentException("Cycle or duplicate edge at node " + u);
                seen[v] = true;
                order[count++] = v;
                parent[v] = u;
                if (children++ == 0) left[u] = v;
                else right[u] = v;
            }
            if (u != 0 && returns != 1)
                throw new IllegalArgumentException("Missing or repeated reverse edge at node " + u);
        }
        if (count != tree.length) throw new IllegalArgumentException("Disconnected tree.");
    }

    private record Message(BitSet states, int changes) {
        static Message leaf(int code, int width) {
            BitSet states = new BitSet(width);
            if (code < 0) states.set(0, width);
            else states.set(code);
            return new Message(states, 0);
        }

        static Message join(Message a, Message b) {
            BitSet common = (BitSet) a.states.clone();
            common.and(b.states);
            int cost = a.changes + b.changes;
            if (common.isEmpty()) {
                common.or(a.states);
                common.or(b.states);
                cost++;
            }
            return new Message(common, cost);
        }
    }

    // All messages toward tip 0, followed by the score across the first edge.
    private int score(Message[] inward) {
        for (int i = order.length - 1; i > 0; i--) {
            int u = order[i];
            if (u >= n) inward[u] = Message.join(inward[left[u]], inward[right[u]]);
        }
        return Message.join(inward[0], inward[order[1]]).changes;
    }

    private Review review(String[] labels) {
        var frequencies = new TreeMap<String, Integer>();
        int total = 0;
        for (String label : labels) {
            if (label == null) continue;
            frequencies.merge(label, 1, Integer::sum);
            total++;
        }
        List<String> names = List.copyOf(frequencies.keySet());
        var codes = new TreeMap<String, Integer>();
        for (int i = 0; i < names.size(); i++) codes.put(names.get(i), i);
        Message[] inward = new Message[order.length];
        // One anonymous state keeps the all-missing score at zero. It is
        // never included in a result because there are no observed labels.
        int width = Math.max(1, names.size());
        for (int i = 0; i < n; i++)
            inward[i] = Message.leaf(labels[i] == null ? -1 : codes.get(labels[i]), width);
        int changes = score(inward);

        // The reverse message across a tip edge depends only on other tips.
        // This gives all leave-one-out optima without resolving ties by order.
        Message[] outward = new Message[order.length];
        outward[0] = inward[order[1]];
        outward[order[1]] = inward[0];
        for (int i = 1; i < order.length; i++) {
            int u = order[i];
            if (u < n) continue;
            outward[left[u]] = Message.join(outward[u], inward[right[u]]);
            outward[right[u]] = Message.join(outward[u], inward[left[u]]);
        }

        var tips = new ArrayList<Tip>(n);
        for (int i = 0; i < n; i++) {
            String label = labels[i];
            int copies = label == null ? 0 : frequencies.get(label) - 1;
            var optimal = new ArrayList<String>();
            BitSet states = outward[i].states;
            for (int j = states.nextSetBit(0); j >= 0 && j < names.size(); j = states.nextSetBit(j + 1)) {
                String name = names.get(j);
                if (copies != 0 || !name.equals(label)) optimal.add(name);
            }
            int penalty = copies == 0 ? -1 : optimal.contains(label) ? 0 : 1;
            tips.add(new Tip(i, List.copyOf(optimal), penalty, copies));
        }

        var groups = new ArrayList<Group>();
        for (String name : names) groups.add(group(labels, name, frequencies.get(name), total));
        return new Review(changes, List.copyOf(tips), List.copyOf(groups));
    }

    private Group group(String[] labels, String name, int size, int total) {
        Message[] membership = new Message[order.length];
        // Starting from the empty set (size errors), adding a known member
        // removes one error and adding a known nonmember introduces one.
        int[] delta = new int[order.length];
        for (int i = 0; i < n; i++) {
            int state = labels[i] == null ? -1 : name.equals(labels[i]) ? 1 : 0;
            membership[i] = Message.leaf(state, 2);
            delta[i] = state < 0 ? 0 : state == 1 ? -1 : 1;
        }
        int best = total;
        for (int i = order.length - 1; i > 0; i--) {
            int u = order[i];
            if (u >= n) delta[u] = delta[left[u]] + delta[right[u]];
            int errors = size + delta[u];
            best = Math.min(best, Math.min(errors, total - errors));
        }
        return new Group(name, size, score(membership), best);
    }
}
