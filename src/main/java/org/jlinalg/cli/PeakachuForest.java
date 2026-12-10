/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPInputStream;

/** Portable finite-feature, binary sklearn RandomForestClassifier inference. */
final class PeakachuForest {
    private record Node(int left, int right, int feature, double threshold, double probability) {}
    private final List<Node[]> trees;
    final int width;

    private PeakachuForest(List<Node[]> trees, int width) {
        this.trees = trees;
        this.width = width;
    }

    static PeakachuForest read(Path file) throws IOException {
        try (var bytes = Files.newInputStream(file);
             var decoded = file.toString().endsWith(".gz") ? new GZIPInputStream(bytes) : bytes;
             var reader = new BufferedReader(new InputStreamReader(decoded, StandardCharsets.UTF_8))) {
            String line = reader.readLine();
            String[] info = line == null ? new String[0] : line.split("\\t", -1);
            if (info.length != 3 || !info[0].equals("peakachu-forest-v1"))
                throw new IOException("Use a peakachu-forest-v1 TSV from export_forest.py");
            int features = Integer.parseInt(info[1]);
            int expectedTrees = Integer.parseInt(info[2]);
            int side = (int) Math.sqrt(features);
            if (side < 3 || side % 2 == 0 || (long) side * side != features || expectedTrees < 1)
                throw new IOException("Forest requires an odd square window, side >=3, and at least one tree");
            if (!"tree\tnode\tleft\tright\tfeature\tthreshold\tclass0\tclass1".equals(reader.readLine()))
                throw new IOException("Incorrect columns in portable forest");
            var trees = new ArrayList<Node[]>();
            var nodes = new ArrayList<Node>();
            while ((line = reader.readLine()) != null) {
                String[] v = line.split("\\t", -1);
                if (v.length != 8) throw new IOException("Expected eight forest columns at tree " + trees.size());
                int tree = Integer.parseInt(v[0]);
                if (tree == trees.size() + 1 && !nodes.isEmpty()) {
                    trees.add(checked(nodes));
                    nodes.clear();
                }
                if (tree != trees.size() || Integer.parseInt(v[1]) != nodes.size() || tree >= expectedTrees)
                    throw new IOException("Forest tree and node IDs must be contiguous, ordered and zero-based");
                int left = Integer.parseInt(v[2]);
                int right = Integer.parseInt(v[3]);
                int feature = Integer.parseInt(v[4]);
                double threshold = Double.parseDouble(v[5]);
                double zero = Double.parseDouble(v[6]);
                double one = Double.parseDouble(v[7]);
                if (!Double.isFinite(zero + one) || zero < 0 || one < 0 || zero + one <= 0)
                    throw new IOException("Invalid binary class weights in tree " + tree + ", node " + nodes.size());
                if (left == -1 && right == -1) {
                    if (feature != -2) throw new IOException("Unexpected sklearn leaf feature");
                } else if (left <= nodes.size() || right <= nodes.size() || left == right ||
                           feature < 0 || feature >= features || !Double.isFinite(threshold)) {
                    throw new IOException("Invalid branch at tree " + tree + ", node " + nodes.size());
                }
                nodes.add(new Node(left, right, feature, threshold, one / (one + zero)));
            }
            if (nodes.isEmpty()) throw new IOException("No forest nodes");
            trees.add(checked(nodes));
            if (trees.size() != expectedTrees) throw new IOException("Portable forest tree count disagrees with header");
            return new PeakachuForest(trees, side / 2);
        }
    }

    private static Node[] checked(List<Node> source) throws IOException {
        boolean[] child = new boolean[source.size()];
        for (Node n : source) {
            if (n.left < 0) continue;
            for (int id : new int[]{n.left, n.right}) {
                if (id >= child.length || child[id]) throw new IOException("Shared or out-of-bounds forest node");
                child[id] = true;
            }
        }
        for (int i = 1; i < child.length; i++)
            if (!child[i]) throw new IOException("Unreachable forest node " + i);
        return source.toArray(Node[]::new);
    }

    double probability(float[] features) {
        double sum = 0;
        for (Node[] tree : trees) {
            Node n = tree[0];
            while (n.left >= 0) n = tree[features[n.feature] <= n.threshold ? n.left : n.right];
            sum += n.probability;
        }
        return sum / trees.size();
    }
}
