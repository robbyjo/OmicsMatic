/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import org.jlinalg.phylogeny.NewickReader;
import org.jlinalg.phylogeny.NewickTree;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

/** Summarizes released population counts on the nodes of a rooted clustering tree. */
final class FineStructureClades {
    private FineStructureClades() {}

    private static final class Composition {
        final Map<String,Long> populations = new TreeMap<>();
        long total;
        long focusCount;
        int leaves;
        String first;
        String last;
    }

    private static String field(String s) throws IOException {
        if (s == null || s.isBlank() || s.chars().anyMatch(Character::isISOControl)) {
            throw new IOException("Expected a nonempty label without control characters");
        }
        return s;
    }

    private static NewickTree tree(Path file) throws IOException {
        try (var input = new NewickReader(FollowupSupport.textReader(file))) {
            var tree = input.nextTree();
            if (tree == null || input.nextTree() != null) throw new IOException("Expected exactly one complete rooted Newick tree");
            return tree;
        }
    }

    private static Set<String> focus(Path file) throws IOException {
        var selected = new LinkedHashSet<String>();
        if (file == null) return selected;
        try (var input = FollowupSupport.textReader(file)) {
            for (String line; (line = input.readLine()) != null;) {
                if (line.isBlank()) continue;
                String group = field(line.strip());
                if (!selected.add(group)) throw new IOException("Duplicate focus population: " + group);
            }
        }
        if (selected.isEmpty()) throw new IOException("No population labels in focus list");
        return selected;
    }

    private static void readObservations(Path file, NewickTree tree, List<Composition> nodes) throws IOException {
        try (var input = FollowupSupport.textReader(file)) {
            String first = input.readLine();
            if (first == null) throw new IOException("Empty population-count table");
            var columns = Arrays.asList(first.replaceFirst("^\\uFEFF","").split("\t",-1));
            for (String key : List.of("leaf","population","count")) {
                if (columns.indexOf(key) < 0 || columns.indexOf(key) != columns.lastIndexOf(key)) {
                    throw new IOException("Expected exactly one " + key + " column in population-count table");
                }
            }
            int leaf = columns.indexOf("leaf"), pop = columns.indexOf("population"), count = columns.indexOf("count");
            for (String line; (line = input.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] values = line.split("\t",-1);
                if (values.length != columns.size()) throw new IOException("Incorrect number of fields in population-count table");
                String tip = field(values[leaf]);
                String group = field(values[pop]);
                Integer id = tree.leafNodes().get(tip);
                if (id == null) throw new IOException("Count table names an unknown tree leaf: " + tip);
                long n;
                try { n = Long.parseLong(values[count]); }
                catch (NumberFormatException invalid) { throw new IOException("Expected an integer count at leaf " + tip, invalid); }
                if (n < 0) throw new IOException("Negative population count at leaf " + tip);
                if (nodes.get(id).populations.putIfAbsent(group,n) != null) {
                    throw new IOException("Duplicate leaf/population row: " + tip + " / " + group);
                }
            }
        }
    }

    static void calculate(Map<String,String> options, Path stage, Map<String,Object> manifest) throws IOException {
        var paths = new LinkedHashMap<String,Path>();
        for (String key : List.of("tree","counts")) paths.put(key,Path.of(FollowupSupport.required(options,key)));
        if (options.containsKey("focus")) paths.put("focus",Path.of(options.get("focus")));
        var hashes = new LinkedHashMap<String,String>();
        for (var entry : paths.entrySet()) hashes.put(entry.getKey(),FollowupSupport.hash(entry.getValue()));
        var tree = tree(paths.get("tree"));
        var selected = focus(paths.get("focus"));
        var nodes = new ArrayList<Composition>(tree.nodes().size());
        for (var n : tree.nodes()) nodes.add(new Composition());
        readObservations(paths.get("counts"),tree,nodes);
        for (int i = nodes.size() - 1; i >= 0; i--) {
            var node = tree.nodes().get(i);
            var composition = nodes.get(i);
            if (node.label() != null && !node.label().isEmpty()) field(node.label());
            if (node.isLeaf()) {
                composition.first = composition.last = field(node.label());
                composition.leaves = 1;
                composition.populations.values().removeIf(n -> n == 0);
                if (composition.populations.isEmpty()) throw new IOException("Missing observed counts for tree leaf " + node.label());
            } else {
                for (int child : node.children()) {
                    var subtree = nodes.get(child);
                    if (composition.first == null) composition.first = subtree.first;
                    composition.last = subtree.last;
                    composition.leaves = Math.addExact(composition.leaves,subtree.leaves);
                    subtree.populations.forEach((p,n) -> composition.populations.merge(p,n,Math::addExact));
                }
            }
            for (var entry : composition.populations.entrySet()) {
                composition.total = Math.addExact(composition.total,entry.getValue());
                if (selected.contains(entry.getKey())) composition.focusCount = Math.addExact(composition.focusCount,entry.getValue());
            }
        }
        var root = nodes.get(tree.root());
        for (String s : selected) if (!root.populations.containsKey(s)) throw new IOException("No observed count for focus population " + s);
        try (var table = Files.newBufferedWriter(stage.resolve("results.tsv"));
             var clades = Files.newBufferedWriter(stage.resolve("clades.tsv"))) {
            table.write("node\tpopulation\tcount\n");
            clades.write("node\tparent\tlabel\tfirst_leaf\tlast_leaf\tleaves\tindividuals\tfocus_individuals\n");
            for (var node : tree.nodes()) {
                var item = nodes.get(node.id());
                String label = node.label() == null ? "" : node.label();
                String parent = node.id() == tree.root() ? "" : Integer.toString(node.parent());
                clades.write(node.id() + "\t" + parent + "\t" + label + "\t" + item.first + "\t" + item.last +
                        "\t" + item.leaves + "\t" + item.total + "\t" + item.focusCount + "\n");
                for (var entry : item.populations.entrySet()) table.write(node.id() + "\t" + entry.getKey() + "\t" + entry.getValue() + "\n");
            }
        }
        var summary = new LinkedHashMap<String,Object>();
        summary.put("nodes",nodes.size());
        summary.put("leaves",root.leaves);
        summary.put("populations",root.populations.size());
        summary.put("individuals",root.total);
        if (!selected.isEmpty()) {
            int mrca = tree.root();
            for (var node : tree.nodes()) {
                if (nodes.get(node.id()).focusCount == root.focusCount) mrca = node.id();
            }
            var item = nodes.get(mrca);
            summary.put("focus_node",mrca);
            summary.put("focus_leaves",item.leaves);
            summary.put("focus_individuals",item.focusCount);
            summary.put("focus_clade_individuals",item.total);
            try (var output = Files.newBufferedWriter(stage.resolve("focus.tsv"))) {
                output.write("population\tcount\trequested\n");
                for (var entry : item.populations.entrySet()) {
                    output.write(entry.getKey() + "\t" + entry.getValue() + "\t" + selected.contains(entry.getKey()) + "\n");
                }
            }
        }
        for (var entry : paths.entrySet()) if (!hashes.get(entry.getKey()).equals(FollowupSupport.hash(entry.getValue()))) {
            throw new IOException("Input changed during calculation: " + entry.getValue());
        }
        manifest.put("input_sha256",hashes);
        manifest.put("native_summary",summary);
        Files.writeString(stage.resolve("summary.json"),new Gson().toJson(summary) + "\n");
    }
}
