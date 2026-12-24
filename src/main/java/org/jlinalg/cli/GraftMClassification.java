/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/** Rank-wise confidence reduction for GraftM 0.14 classified placements. */
final class GraftMClassification {
    private GraftMClassification() {}

    record Hit(String id, double weight) {}

    record Call(List<String> lineage, List<Double> confidence, int unknown) {
        Call {
            lineage = List.copyOf(lineage);
            confidence = List.copyOf(confidence);
        }
    }

    /** Taxonomy paths include Root. Order of first placement is significant for shared labels. */
    static Call assign(Map<String,List<String>> taxonomy, List<Hit> hits, double cutoff, boolean resolve) {
        if (!(cutoff >= 0 && cutoff <= 1)) throw new IllegalArgumentException("Use a cutoff between zero and one");
        Map<String,Double> masses = new LinkedHashMap<>();
        int unknown = 0;
        for (Hit hit : hits) {
            if (!Double.isFinite(hit.weight) || hit.weight < 0)
                throw new IllegalArgumentException("Expected finite nonnegative likelihood weights");
            if (hit.id == null || !taxonomy.containsKey(hit.id)) {
                unknown++;
                continue;
            }
            masses.merge(hit.id, hit.weight, Double::sum);
        }
        if (masses.isEmpty()) throw new IllegalArgumentException("No placement matched a taxonomy ID");
        // GraftM applies a fixed raw threshold to a single ID, even in resolve mode.
        if (masses.size() == 1) {
            var only = masses.entrySet().iterator().next();
            double weight = only.getValue();
            if (!Double.isFinite(weight) || weight < 0.75)
                throw new IllegalArgumentException("A single known ID needs raw weight of at least 0.75");
            var path = taxonomy.get(only.getKey());
            return new Call(path, java.util.Collections.nCopies(path.size(), weight), unknown);
        }

        double total = masses.values().stream().mapToDouble(Double::doubleValue).sum();
        if (!Double.isFinite(total) || total <= 0)
            throw new IllegalArgumentException("The sum of known likelihood weights must be positive and finite");
        List<Map<String,Double>> byRank = new ArrayList<>();
        Map<String,String> firstParent = new HashMap<>();
        for (var entry : masses.entrySet()) {
            var path = taxonomy.get(entry.getKey());
            double probability = entry.getValue() / total;
            for (int depth = 0; depth < path.size(); depth++) {
                if (byRank.size() == depth) byRank.add(new HashMap<>());
                String label = path.get(depth);
                if (!firstParent.containsKey(label))
                    firstParent.put(label, depth == 0 ? null : path.get(depth - 1));
                byRank.get(depth).merge(label, probability, Double::sum);
            }
        }
        List<String> path = new ArrayList<>();
        List<Double> confidence = new ArrayList<>();
        for (var rank : byRank) {
            String best = null;
            double weight = -1;
            for (var entry : rank.entrySet()) {
                String label = entry.getKey();
                String parent = firstParent.get(label);
                if (resolve && parent != null && !path.contains(parent)) continue;
                double candidate = entry.getValue();
                if (candidate > weight || (candidate == weight && compareLabels(label, best) > 0)) {
                    best = label;
                    weight = candidate;
                }
            }
            // Ordinary mode evaluates each rank independently and uses strict inequality.
            if (best != null && (resolve || weight > cutoff)) {
                path.add(best);
                confidence.add(weight);
            }
        }
        if (path.isEmpty()) throw new IllegalArgumentException("No rank passed the placement cutoff");
        return new Call(path, confidence, unknown);
    }

    // Python orders tied labels by Unicode code point, not UTF-16 code unit.
    private static int compareLabels(String left, String right) {
        for (int i = 0, j = 0; i < left.length() && j < right.length();) {
            int a = left.codePointAt(i), b = right.codePointAt(j);
            if (a != b) return Integer.compare(a, b);
            i += Character.charCount(a);
            j += Character.charCount(b);
        }
        return Integer.compare(left.length(), right.length());
    }
}
