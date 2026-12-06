/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import org.jlinalg.phylogeny.NewickTree;
import org.jlinalg.phylogeny.NewickTree.Node;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeSet;

/** TreeAnnotator's log-MCC criterion and height summaries for ordinary rooted bifurcating trees. */
final class TreeAnnotatorNative {
    private TreeAnnotatorNative() { }

    private static final Gson JSON = new Gson();
    private static final double DEFAULT_LENGTH = 0.001f; // BEAST2 TreeParser stores its default via a float literal.

    static Map<String,Object> run(Path file, Map<String,String> opts, Path out) throws IOException {
        int percent = Integer.parseInt(opts.getOrDefault("burnin-percent", "0"));
        if (percent < 0 || percent > 99) throw new IOException("--burnin-percent must be 0 through 99");
        String mode = opts.getOrDefault("heights", "ca");
        if (!List.of("ca", "mean", "median", "keep").contains(mode))
            throw new IOException("--heights must be ca, mean, median or keep");
        int total = TreeAnnotatorNativeTrees.visit(file, (i, name, tree, translation) -> { });
        if (total == 0) throw new IOException("No rooted trees in the input; provide a Newick posterior or a NEXUS TREES block");
        int burn = (int)((long)percent * total / 100);
        int retained = total - burn;
        Posterior posterior = new Posterior();
        TreeAnnotatorNativeTrees.visit(file, (i, name, tree, translation) -> {
            if (i <= burn) return;
            Sample sample = posterior.parse(tree, translation);
            for (int j = 0; j < sample.clades.length; j++)
                posterior.heights.computeIfAbsent(sample.clades[j], unused -> new Draws()).add(sample.height[j]);
        });
        writeClades(out.resolve("clades.tsv"), posterior, retained);
        Maximum mcc = new Maximum();
        try (BufferedWriter w = Files.newBufferedWriter(out.resolve("tree-scores.tsv"))) {
            w.write("input_tree\tretained_tree\ttree_name\tlog_clade_credibility\n");
            TreeAnnotatorNativeTrees.visit(file, (i, name, tree, translation) -> {
                if (i <= burn) return;
                Sample sample = posterior.parse(tree, translation);
                double score = sample.score(posterior.heights, retained);
                w.write(i + "\t" + (i-burn) + "\t" + tsv(name) + "\t" + score + "\n");
                if (score > mcc.score) {
                    mcc.score = score;
                    mcc.ordinal = i;
                    mcc.name = name;
                    mcc.tree = sample;
                    mcc.ties = 1;
                } else if (score == mcc.score) mcc.ties++;
            });
        }
        Sample target = mcc.tree;
        Draws[] common = new Draws[target.clades.length];
        if (mode.equals("ca")) {
            Arrays.setAll(common, i -> new Draws());
            TreeAnnotatorNativeTrees.visit(file, (i, name, tree, translation) -> {
                if (i > burn) posterior.parse(tree, translation).addAncestorHeights(target, common);
            });
        }
        List<String> warnings = new ArrayList<>();
        writeTarget(out, posterior, retained, target, mode, common, warnings);
        Map<String,Object> result = new LinkedHashMap<>();
        result.put("input_trees", total); result.put("discarded_trees", burn);
        result.put("retained_trees", retained); result.put("taxa", posterior.labels.size());
        result.put("distinct_clades_including_tips", posterior.heights.size());
        result.put("selected_input_tree", mcc.ordinal); result.put("selected_tree_name", mcc.name);
        result.put("maximum_log_clade_credibility", mcc.score);
        result.put("exact_score_ties_at_maximum", mcc.ties);
        result.put("heights", mode); result.put("warnings", warnings);
        return result;
    }

    private static final class Maximum {
        private double score = Double.NEGATIVE_INFINITY;
        private int ordinal, ties;
        private String name;
        private Sample tree;
    }

    private static final class Posterior {
        private List<String> labels;
        private final Map<String,Integer> indices = new HashMap<>();
        private final Map<BitSet,Draws> heights = new LinkedHashMap<>();

        Sample parse(String newick, Map<String,String> translation) throws IOException {
            NewickTree tree = NewickTree.parse(newick);
            if (labels == null) {
                TreeSet<String> names = new TreeSet<>();
                for (String tip : tree.taxa()) names.add(translate(tip, translation));
                labels = List.copyOf(names);
                for (int i = 0; i < labels.size(); i++) indices.put(labels.get(i), i);
            }
            return new Sample(tree, translation, indices);
        }
        String members(BitSet clade) {
            List<String> names = new ArrayList<>(clade.cardinality());
            for (int i = clade.nextSetBit(0); i >= 0; i = clade.nextSetBit(i+1)) names.add(labels.get(i));
            return JSON.toJson(names);
        }
    }

    private static String translate(String name, Map<String,String> translation) throws IOException {
        if (translation.isEmpty()) return name;
        String label = translation.get(name);
        if (label == null) throw new IOException("Missing NEXUS TRANSLATE entry for tip " + name);
        return label;
    }

    private static final class Sample {
        private final List<Node> nodes;
        private final BitSet[] clades;
        private final double[] height;
        private final int[] depth;
        private final int[] leaves;

        Sample(NewickTree tree, Map<String,String> translation, Map<String,Integer> taxa) throws IOException {
            nodes = tree.nodes();
            if (taxa.size() < 2 || tree.taxa().size() != taxa.size())
                throw new IOException("Each retained tree must contain the same two or more distinct taxa");
            clades = new BitSet[nodes.size()]; height = new double[nodes.size()]; depth = new int[nodes.size()];
            leaves = new int[taxa.size()];
            Arrays.fill(leaves, -1);
            double minTip = Double.POSITIVE_INFINITY;
            for (Node node : nodes) {
                int j = node.id(), p = node.parent();
                double length = node.branchLength() == null ? DEFAULT_LENGTH : node.branchLength();
                if (p >= 0 && length < 0) throw new IOException("Negative input branch length; inspect the posterior tree");
                height[j] = (p < 0 ? 0 : height[p]) - length;
                if (!Double.isFinite(height[j])) throw new IOException("Nonfinite cumulative tree length");
                if (p >= 0) depth[j] = depth[p] + 1;
                if (node.isLeaf()) {
                    String label = translate(node.label(), translation);
                    Integer index = taxa.get(label);
                    if (index == null || leaves[index] >= 0) throw new IOException("Inconsistent posterior taxa at " + label);
                    leaves[index] = j;
                    clades[j] = new BitSet();
                    clades[j].set(index);
                    minTip = Math.min(minTip, height[j]);
                } else if (node.children().size() != 2)
                    throw new IOException("Use original TreeAnnotator to resolve multifurcations or single-child nodes");
            }
            for (int i = 0; i < height.length; i++) height[i] -= minTip;
            for (int j = nodes.size()-1; j >= 0; j--) {
                Node node = nodes.get(j);
                if (node.isLeaf()) {
                    if (height[j] == height[node.parent()])
                        throw new IOException("Zero terminal duration indicates a sampled ancestor; use original TreeAnnotator with a compatible height mode");
                } else {
                    clades[j] = (BitSet)clades[node.children().get(0)].clone();
                    clades[j].or(clades[node.children().get(1)]);
                }
            }
        }
        double score(Map<BitSet,Draws> distribution, int n) {
            double[] scores = new double[nodes.size()];
            for (int j = nodes.size()-1; j >= 0; j--) {
                Node node = nodes.get(j);
                if (!node.isLeaf())
                    scores[j] = scores[node.children().get(0)] + scores[node.children().get(1)]
                            + Math.log((double)distribution.get(clades[j]).size / n);
            }
            return scores[0];
        }
        void addAncestorHeights(Sample target, Draws[] values) {
            int[] match = new int[target.nodes.size()];
            for (int j = match.length-1; j >= 0; j--) {
                Node node = target.nodes.get(j);
                match[j] = node.isLeaf() ? leaves[target.clades[j].nextSetBit(0)]
                        : commonAncestor(match[node.children().get(0)], match[node.children().get(1)]);
                values[j].add(height[match[j]]);
            }
        }
        private int commonAncestor(int a, int b) {
            while (depth[a] > depth[b]) a = nodes.get(a).parent();
            while (depth[b] > depth[a]) b = nodes.get(b).parent();
            while (a != b) { a = nodes.get(a).parent(); b = nodes.get(b).parent(); }
            return a;
        }
    }

    /** Constant distributions occupy a single scalar, including most tips of contemporaneous samples. */
    private static final class Draws {
        private int size;
        private double first, sum;
        private double[] data;
        private Stats stats;
        void add(double value) {
            if (size == 0) first = value;
            if (data == null && value != first) {
                data = new double[Math.max(8, size+1)];
                Arrays.fill(data, 0, size, first);
            }
            if (data != null) {
                if (size == data.length) data = Arrays.copyOf(data, Math.multiplyExact(size, 2));
                data[size] = value;
            }
            sum += value; size++;
        }
        Stats stats() {
            if (stats != null) return stats;
            if (data == null) stats = new Stats(sum / size, first, first, first, first, first);
            else {
                Arrays.sort(data, 0, size);
                int width = (int)Math.round(0.95 * size);
                int best = 0;
                for (int i = 1; i + width <= size; i++)
                    if (data[i+width-1] - data[i] < data[best+width-1] - data[best]) best = i;
                double median = size % 2 == 0 ? (data[size/2-1] + data[size/2]) / 2 : data[size/2];
                stats = new Stats(sum/size, median, data[best], data[best+width-1], data[0], data[size-1]);
            }
            return stats;
        }
    }
    private record Stats(double mean, double median, double lower, double upper, double min, double max) {
        String row() { return mean + "\t" + median + "\t" + lower + "\t" + upper + "\t" + min + "\t" + max; }
    }

    private static final String STATS = "mean\tmedian\thpd95_low\thpd95_high\tminimum\tmaximum";

    private static void writeClades(Path file, Posterior p, int n) throws IOException {
        try (BufferedWriter w = Files.newBufferedWriter(file)) {
            w.write("taxa_json\ttaxon_count\toccurrences\tposterior\t" + STATS + "\n");
            for (Map.Entry<BitSet,Draws> entry : p.heights.entrySet()) {
                BitSet key = entry.getKey(); Draws draws = entry.getValue();
                w.write(p.members(key) + "\t" + key.cardinality() + "\t" + draws.size + "\t"
                        + (double)draws.size/n + "\t" + draws.stats().row() + "\n");
            }
        }
    }

    private static void writeTarget(Path out, Posterior p, int n, Sample tree, String mode,
                                    Draws[] common, List<String> warnings) throws IOException {
        double[] selected = new double[tree.nodes.size()];
        boolean negative = false;
        try (BufferedWriter w = Files.newBufferedWriter(out.resolve("target-nodes.tsv"))) {
            w.write("node\tparent\ttaxa_json\tposterior\tselected_sample_height\toutput_height\tconditional_draws\t"
                    + STATS + "\tca_mean\tca_median\tca_hpd95_low\tca_hpd95_high\tca_minimum\tca_maximum\n");
            for (Node node : tree.nodes) {
                int j = node.id(), parent = node.parent();
                Draws d = p.heights.get(tree.clades[j]);
                Stats s = d.stats();
                selected[j] = switch (mode) {
                    case "mean" -> s.mean;
                    case "median" -> s.median;
                    case "ca" -> common[j].stats().mean;
                    default -> tree.height[j];
                };
                if (parent >= 0 && selected[parent] < selected[j]) negative = true;
                w.write(j + "\t" + (parent < 0 ? "" : parent) + "\t" + p.members(tree.clades[j]) + "\t"
                        + (double)d.size/n + "\t" + tree.height[j] + "\t" + selected[j] + "\t" + d.size
                        + "\t" + s.row() + "\t" + (common[j] == null ? "\t\t\t\t\t" : common[j].stats().row()) + "\n");
            }
        }
        if (negative) warnings.add("Selected heights produce negative branch lengths; target.nwk preserves these values.");
        try (BufferedWriter w = Files.newBufferedWriter(out.resolve("target.nwk"))) {
            ArrayDeque<Object> stack = new ArrayDeque<>();
            stack.push(0);
            while (!stack.isEmpty()) {
                Object item = stack.pop();
                if (item instanceof String s) { w.write(s); continue; }
                int j = (Integer)item;
                Node node = tree.nodes.get(j);
                String edge = j == 0 ? "" : ":" + (selected[node.parent()] - selected[j]);
                if (node.isLeaf()) {
                    String label = p.labels.get(tree.clades[j].nextSetBit(0));
                    w.write("'" + label.replace("'", "''") + "'" + edge);
                } else {
                    w.write("(");
                    stack.push(")[&posterior=" + (double)p.heights.get(tree.clades[j]).size/n + "]" + edge);
                    stack.push(node.children().get(1)); stack.push(","); stack.push(node.children().get(0));
                }
            }
            w.write(";\n");
        }
    }

    private static String tsv(String value) throws IOException {
        if (value.indexOf('\t') >= 0 || value.indexOf('\n') >= 0 || value.indexOf('\r') >= 0)
            throw new IOException("Tree names cannot contain tabs or newlines in the tree-scores table");
        return value;
    }
}
