/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

/** A thresholded regulator-to-target MI network. All DPI decisions use the same input graph. */
final class AracneApNetwork {
    static final String HEADER = "Regulator\tTarget\tMI";
    private final Map<String, Map<String, Double>> scores = new LinkedHashMap<>();

    private record Edge(String regulator, String target) {}

    void addRegulator(String name) {
        scores.computeIfAbsent(name, unused -> new LinkedHashMap<>());
    }

    void put(String regulator, String target, double value) throws IOException {
        if (regulator.equals(target)) throw new IOException("Remove self-interactions from the supplied MI network: " + regulator);
        if (!(value >= 0) || !Double.isFinite(value)) throw new IOException("Supply finite nonnegative mutual information.");
        addRegulator(regulator);
        if (scores.get(regulator).putIfAbsent(target, value) != null) {
            throw new IOException("Duplicate directed edge from " + regulator + " to " + target);
        }
    }

    static AracneApNetwork infer(ViperActivityInput.Expression data, Set<String> regulators, double cutoff) throws IOException {
        var graph = new AracneApNetwork();
        var rank = new LinkedHashMap<String, int[]>();
        for (int i = 0; i < data.genes().size(); i++) {
            String gene = data.genes().get(i);
            rank.put(gene, AracneApInformation.ranks(gene, data.values()[i]));
        }
        var estimator = new AracneApInformation(data.samples().size());
        for (String regulator : regulators) {
            int[] source = rank.get(regulator);
            if (source == null) throw new IOException("Regulator " + regulator + " is absent. Match IDs or restrict the list to measured regulators.");
            graph.addRegulator(regulator);
            for (var candidate : rank.entrySet()) {
                String target = candidate.getKey();
                if (target.equals(regulator)) continue;
                if (graph.scores.containsKey(target)) {
                    Double reverse = graph.scores.get(target).get(regulator);
                    if (reverse != null) graph.put(regulator, target, reverse);
                } else {
                    double mi = estimator.mutualInformation(source, candidate.getValue());
                    if (mi > cutoff) graph.put(regulator, target, mi);
                }
            }
        }
        return graph;
    }

    static AracneApNetwork read(Path path) throws IOException {
        var graph = new AracneApNetwork();
        try (var in = FollowupSupport.textReader(path)) {
            if (!HEADER.equals(in.readLine())) throw new IOException("Expected tab-separated edge columns Regulator, Target and MI.");
            String line;
            while ((line = in.readLine()) != null) {
                String[] parts = line.split("\t", -1);
                if (parts.length != 3 || parts[0].isBlank() || parts[1].isBlank()) {
                    throw new IOException("Each edge needs two nonempty IDs and one MI value.");
                }
                graph.put(parts[0], parts[1], ViperActivityInput.finite(parts[2], "mutual information"));
            }
        }
        return graph;
    }

    int size() {
        return scores.values().stream().mapToInt(Map::size).sum();
    }

    int prune() throws IOException {
        var removed = new HashSet<Edge>();
        var seen = new HashSet<Edge>();
        for (var entry : scores.entrySet()) {
            String first = entry.getKey();
            for (var bridge : entry.getValue().entrySet()) {
                String second = bridge.getKey();
                var other = scores.get(second);
                if (other == null) continue;
                Double reverse = other.get(first);
                double firstBridge = bridge.getValue();
                double secondBridge = reverse == null ? firstBridge : reverse;
                // Independent summation of reciprocal MI can differ in the last few binary digits.
                double rounding = Math.max(1e-14, 16 * Math.ulp(Math.max(firstBridge, secondBridge)));
                if (Math.abs(firstBridge - secondBridge) > rounding) {
                    throw new IOException("Reciprocal regulator MI values disagree for " + first + " and " + second + ". Supply one symmetric pairwise estimate.");
                }
                if (seen.contains(new Edge(second, first))) continue;
                seen.add(new Edge(first, second));
                var smaller = entry.getValue().size() <= other.size() ? entry.getValue() : other;
                for (String target : smaller.keySet()) {
                    Double a = entry.getValue().get(target);
                    Double b = other.get(target);
                    if (a == null || b == null) continue;
                    if (a < b && a < firstBridge) removed.add(new Edge(first, target));
                    if (b < a && b < secondBridge) removed.add(new Edge(second, target));
                }
            }
        }
        for (Edge edge : removed) scores.get(edge.regulator()).remove(edge.target());
        return removed.size();
    }

    void write(Path output) throws IOException {
        try (var writer = Files.newBufferedWriter(output)) {
            writer.write(HEADER);
            writer.newLine();
            for (var source : new TreeMap<>(scores).entrySet()) {
                for (var target : new TreeMap<>(source.getValue()).entrySet()) {
                    writer.write(source.getKey() + "\t" + target.getKey() + "\t" + target.getValue());
                    writer.newLine();
                }
            }
        }
    }
}
