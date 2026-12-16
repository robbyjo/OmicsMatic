/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import org.jlinalg.phylogeny.NewickReader;
import org.jlinalg.phylogeny.NewickTree;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

final class PhylipConsensus {
    private PhylipConsensus() {}
    static final String HELP = """
            phylip consensus --trees FILE[.gz] --out NEW [--rooted false] [--outgroup TAXON]
              [--method extended|majority|strict|threshold] [--threshold FRACTION]
            Supply complete Newick trees on the same named taxa, optionally with [weight] before the semicolon.
            The default is unrooted extended majority rule with the first tip of the first tree as outgroup.
            For threshold consensus supply 0.5 <= FRACTION < 1; strict requests unanimous groups.
            Outputs consensus.nwk and support.tsv with full-precision weights and excluded splits.
            """;
    private static final Gson JSON = new Gson();
    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[Ee][+-]?[0-9]+)?");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP); return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("trees", "out", "rooted", "outgroup", "method", "threshold"));
            return VariantScoreAnalysis.execute("PHYLIP", "consensus", options, out, err,
                    (work, manifest, warnings) -> run(options, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage()); return 2;
        }
    }

    private static void run(Map<String,String> options, Path work, Map<String,Object> manifest,
                            List<String> warnings) throws IOException {
        Path path = Path.of(FollowupSupport.required(options, "trees"));
        String method = options.getOrDefault("method", "extended");
        if (!Set.of("extended", "majority", "strict", "threshold").contains(method))
            throw new IllegalArgumentException("Unknown PHYLIP consensus method " + method);
        if (method.equals("threshold") != options.containsKey("threshold"))
            throw new IllegalArgumentException("Supply --threshold exactly when --method threshold is selected");
        double cutoff = FollowupSupport.number(options, "threshold", 0.5);
        if (!(cutoff >= 0.5 && cutoff < 1.0))
            throw new IllegalArgumentException("Threshold must be at least 0.5 and below 1; use --method strict for unanimity");
        boolean rooted = FollowupSupport.bool(options, "rooted", false);
        if (rooted && options.containsKey("outgroup"))
            throw new IllegalArgumentException("Select an outgroup only for unrooted input");
        var groups = new PhylipGroups();
        var roster = new LinkedHashMap<String,Integer>();
        int outgroup = -1;
        long records = 0;
        double total = 0;
        try (var trees = openTrees(path)) {
            NewickTree tree;
            while ((tree = trees.nextTree()) != null) {
                ++records;
                if (records == 1) {
                    for (var node : tree.nodes()) if (node.isLeaf()) roster.put(node.label(), roster.size());
                    if (roster.size() < 2) throw new IOException("At least two named tips are required");
                    if (!rooted) {
                        String name = options.getOrDefault("outgroup", roster.keySet().iterator().next());
                        if (!roster.containsKey(name)) throw new IOException("Unknown outgroup: " + name);
                        outgroup = roster.get(name);
                    }
                } else if (!tree.taxa().equals(roster.keySet())) {
                    throw new IOException("Tree " + records + " has a different set of taxa");
                }
                double w = weight(tree);
                total += w;
                if (!Double.isFinite(total)) throw new IOException("Sum of tree weights is outside the finite range");
                groups.observe(tree, roster, outgroup, w);
            }
        }
        if (records == 0 || total <= 0) throw new IOException("Require trees with a positive total weight");
        var selected = groups.select(method, cutoff, total);
        var names = List.copyOf(roster.keySet());
        writeSupport(work, selected, total, names, outgroup);
        writeNewick(work, selected, total, names, method.equals("strict"));
        long ties = selected.stream().filter(g -> g.reason.equals("incompatible_equal_weight")).count();
        manifest.put("source_version", "PHYLIP consense 3.697");
        manifest.put("trees", records); manifest.put("taxa", names.size()); manifest.put("total_tree_weight", total);
        manifest.put("rooted", rooted); manifest.put("method", method);
        if (method.equals("threshold")) manifest.put("threshold", cutoff);
        if (!rooted) manifest.put("outgroup", names.get(outgroup));
        manifest.put("equal_weight_conflicts", ties);
        if (ties > 0) warnings.add(ties + " competing sets tied a selected incompatible set. PHYLIP's first-tree taxon order and hash/Shell ordering resolve equal weights.");
    }

    /** Stock consumes all records regardless of an optional declared count. */
    static NewickReader openTrees(Path path) throws IOException {
        var reader = FollowupSupport.textReader(path);
        try {
            int c;
            do {
                reader.mark(1);
                c = reader.read();
            } while (c >= 0 && Character.isWhitespace(c));
            reader.reset();
            if (c >= '0' && c <= '9') {
                do { c = reader.read(); } while (c >= '0' && c <= '9');
                while (c == ' ' || c == '\t') c = reader.read();
                if (c != '\r' && c != '\n')
                    throw new IOException("Expected the initial integer count on a separate line before the Newick trees");
            }
            return new NewickReader(reader);
        } catch (IOException | RuntimeException ex) {
            reader.close();
            throw ex;
        }
    }

    static String weightToken(NewickTree tree) throws IOException {
        var comments = tree.nodes().get(tree.root()).comments();
        if (comments.isEmpty()) return null;
        String source = tree.originalText();
        String body = source.substring(0, source.lastIndexOf(';')).stripTrailing();
        String token = null;
        for (int i = 0; i < comments.size(); i++) {
            String comment = comments.get(i);
            String value = comment.substring(1, comment.length() - 1).strip();
            if (value.startsWith("&")) continue;
            boolean terminal = i == comments.size() - 1 && body.endsWith(comment);
            if (!terminal && !DECIMAL.matcher(value).matches()) continue;
            if (!terminal || token != null || !DECIMAL.matcher(value).matches())
                throw new IOException("Require one numeric PHYLIP weight immediately before the semicolon");
            double w = Double.parseDouble(value);
            if (!Double.isFinite(w) || w < 0) throw new IOException("Require finite nonnegative tree weights");
            token = value;
        }
        return token;
    }

    static double weight(NewickTree tree) throws IOException {
        String token = weightToken(tree);
        return token == null ? 1 : Double.parseDouble(token);
    }

    private static void writeSupport(Path work, List<PhylipGroups.Group> groups, double total,
                                     List<String> names, int outgroup) throws IOException {
        try (var table = VariantScoreAnalysis.output(work, "support.tsv", "taxa_json", "kind", "support_weight",
                "total_weight", "fraction", "included", "decision")) {
            for (var g : groups) {
                var members = g.taxa.stream().mapToObj(names::get).toList();
                String kind;
                if (members.size() == 1) kind = "terminal";
                else if (outgroup < 0) kind = "rooted_clade";
                else if (members.size() == names.size() - 1) kind = "outgroup_complement";
                else kind = "unrooted_split";
                table.printRecord(JSON.toJson(members), kind, g.weight, total, g.weight / total, g.included, g.reason);
            }
        }
    }

    private static final class Part {
        final BitSet tips;
        final int count;
        final double weight;
        final List<Part> children = new ArrayList<>();
        Part(BitSet tips, double weight) {
            this.tips = tips;
            this.count = tips.cardinality();
            this.weight = weight;
        }
    }

    private static void writeNewick(Path work, List<PhylipGroups.Group> groups, double total,
                                    List<String> names, boolean strict) throws IOException {
        var all = new BitSet();
        all.set(0, names.size());
        var full = new Part(all, total);
        var parts = new ArrayList<Part>();
        for (var g : groups) if (g.included) parts.add(new Part(g.taxa, g.weight));
        parts.sort(Comparator.comparingInt((Part p) -> p.count).reversed());
        // Each selected set is nested in, or disjoint from, earlier sets.
        // The last container of one member is the smallest prior ancestor.
        Part[] containers = new Part[names.size()];
        Arrays.fill(containers, full);
        for (var p : parts) {
            var parent = containers[p.tips.nextSetBit(0)];
            parent.children.add(p);
            p.tips.stream().forEach(i -> containers[i] = p);
        }
        var pending = new ArrayDeque<Object>();
        try (var writer = Files.newBufferedWriter(work.resolve("consensus.nwk"))) {
            pending.push(";\n");
            pending.push(full);
            while (!pending.isEmpty()) {
                Object token = pending.pop();
                if (token instanceof String s) { writer.write(s); continue; }
                Part p = (Part) token;
                if (p != full && !strict && p.weight >= 1) {
                    String value = new BigDecimal(p.weight).setScale(p.weight < 10 ? 2 : 1, RoundingMode.HALF_EVEN).toPlainString();
                    pending.push(":" + value);
                }
                if (p.count == 1) {
                    String name = names.get(p.tips.nextSetBit(0));
                    writer.write(name.matches("[a-zA-Z0-9_.+\\-]+") ? name : "'" + name.replace("'", "''") + "'");
                } else {
                    if (p.children.size() < 2 || p.children.stream().mapToInt(c -> c.count).sum() != p.count)
                        throw new IOException("Selected PHYLIP groups do not define a complete tree");
                    p.children.sort(Comparator.comparingInt(c -> c.tips.nextSetBit(0)));
                    writer.write("(");
                    pending.push(")");
                    for (int j = p.children.size() - 1; j >= 0; j--) {
                        pending.push(p.children.get(j));
                        if (j > 0) pending.push(",");
                    }
                }
            }
        }
    }
}
