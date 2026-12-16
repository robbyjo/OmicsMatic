/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.phylogeny.NewickReader;
import org.jlinalg.phylogeny.NewickTree;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;
import java.util.regex.Pattern;

final class PhylipOriginalCli {
    static final String HELP = """
            phylip consensus-original --trees FILE[.gz] --out NEW
              [--method extended|majority|strict|threshold] [--threshold FRACTION]
              [--rooted true|false] [--outgroup EXACT_TIP] [--executable CONSENSE] [--timeout-seconds 3600]
            Run PHYLIP consense 3.697 on Newick topologies with identical named tips.
            Terminal [weight] fields are honored. The unrooted default uses the first tip.
            For threshold consensus specify a fraction from 0.5 to 1. Inclusion is strictly greater.
            consensus.nwk restores the original names. outfile and outtree retain the stock aliases.
            Non-strict output lengths are weighted counts of occurrences. Install consense 3.697
            on PATH, set OMICSMATIC_PHYLIP_CONSENSE, or specify --executable.
            """;
    private static final Set<String> OPTIONS = Set.of("trees", "out", "method", "threshold", "rooted",
            "outgroup", "executable", "timeout-seconds");
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final String VERSION = "Consensus tree program, version 3.697";
    private PhylipOriginalCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("phylip", "consensus-original", options, out, err,
                    (work, manifest, warnings) -> consensus(options, work, manifest));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage());
            return 2;
        }
    }

    record Panel(LinkedHashMap<String,String> aliases, long trees, double weight, long weighted) {}

    private static void consensus(Map<String,String> options, Path work, Map<String,Object> manifest) throws Exception {
        Path input = Path.of(FollowupSupport.required(options, "trees")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input)) throw new VariantScoreAnalysis.Unavailable("Restore the input Newick file " + input);
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 3600, 1, Integer.MAX_VALUE);
        Path intree = work.resolve("intree");
        String digest = FollowupSupport.hash(input);
        Panel panel = prepare(input, intree);
        if (!digest.equals(FollowupSupport.hash(input))) throw new IOException("Input tree file changed during validation");
        String method = options.getOrDefault("method", "extended");
        boolean rooted = FollowupSupport.bool(options, "rooted", false);
        String outgroup = options.get("outgroup");
        String buttons = menu(method, options.get("threshold"), rooted, outgroup, panel.aliases);
        Path menuFile = work.resolve("menu.txt");
        Files.writeString(menuFile, buttons);
        String exe = executable(options);
        Path log = work.getParent().resolve("consense-console.txt");
        int status = invoke(exe, work, menuFile, log, timeout);
        manifest.put("original_executable", exe);
        manifest.put("original_exit", status);
        manifest.put("trees_sha256", digest);
        manifest.put("input_trees", panel.trees);
        manifest.put("explicitly_weighted_trees", panel.weighted);
        manifest.put("total_tree_weight", panel.weight);
        manifest.put("taxa", panel.aliases.size());
        manifest.put("method", method);
        manifest.put("rooted", rooted);
        if (options.containsKey("threshold")) manifest.put("threshold", Double.valueOf(options.get("threshold")));
        if (!rooted) manifest.put("outgroup", outgroup == null ? panel.aliases.keySet().iterator().next() : outgroup);
        if (!hasVersion(log)) throw new VariantScoreAnalysis.Unavailable(
                "The executable did not identify itself as PHYLIP consense 3.697. Inspect consense-console.txt and supply --executable");
        if (status != 0) throw new IOException("Original consense exited " + status + ". Inspect consense-console.txt for its diagnostic");
        if (!hasVersion(work.resolve("outfile"))) throw new IOException("Original consense returned an incomplete outfile; inspect consense-console.txt");
        Path raw = work.resolve("outtree");
        if (!Files.isRegularFile(raw)) throw new IOException("Original consense did not write outtree; inspect consense-console.txt");
        var reverse = new LinkedHashMap<String,String>();
        panel.aliases.forEach((name, alias) -> reverse.put(alias, name));
        try (var reader = new NewickReader(Files.newBufferedReader(raw))) {
            NewickTree original = reader.nextTree();
            if (original == null || !original.taxa().equals(reverse.keySet()) || reader.nextTree() != null)
                throw new IOException("Stock outtree must contain one consensus tree with every input taxon");
            Files.writeString(work.resolve("consensus.nwk"), original.relabelLeaves(reverse).strip() + "\n");
        }
        try (var aliases = VariantScoreAnalysis.output(work, "aliases.tsv", "index", "alias", "taxon")) {
            int index = 0;
            for (var pair : panel.aliases.entrySet()) aliases.printRecord(++index, pair.getValue(), pair.getKey());
        }
        Files.delete(intree);
    }

    static String menu(String method, String threshold, boolean rooted, String outgroup, Map<String,String> aliases) {
        int clicks = switch (method) {
            case "extended" -> 0;
            case "strict" -> 1;
            case "majority" -> 2;
            case "threshold" -> 3;
            default -> throw new IllegalArgumentException("Choose extended, majority, strict or threshold for --method");
        };
        if (method.equals("threshold") != (threshold != null))
            throw new IllegalArgumentException("Use --threshold FRACTION with --method threshold");
        if (threshold != null) {
            double value = Double.parseDouble(threshold);
            if (!NUMBER.matcher(threshold).matches() || !Double.isFinite(value) || value < 0.5 || value > 1)
                throw new IllegalArgumentException("--threshold must be a finite decimal from 0.5 to 1");
        }
        StringBuilder keys = new StringBuilder("C\n".repeat(clicks));
        if (rooted) keys.append("R\n");
        if (outgroup != null) {
            if (rooted || !aliases.containsKey(outgroup))
                throw new IllegalArgumentException("--outgroup requires --rooted false and an exact input tip name");
            keys.append("O\n").append(List.copyOf(aliases.keySet()).indexOf(outgroup) + 1).append('\n');
        }
        keys.append("Y\n");
        if (threshold != null) keys.append(threshold).append('\n');
        return keys.toString();
    }

    static Panel prepare(Path input, Path intree) throws IOException {
        var aliases = new LinkedHashMap<String,String>();
        long trees = 0, weighted = 0;
        double total = 0;
        try (var reader = PhylipConsensus.openTrees(input);
             var out = Files.newBufferedWriter(intree)) {
            NewickTree tree;
            while ((tree = reader.nextTree()) != null) {
                if (++trees == 1) {
                    if (tree.taxa().size() < 2) throw new VariantScoreAnalysis.Unavailable("Provide trees with at least two named tips");
                    for (String name : tree.taxa())
                        aliases.put(name, String.format(Locale.ROOT, "T%09d", aliases.size() + 1));
                } else if (!aliases.keySet().equals(tree.taxa())) {
                    throw new IOException("Tree " + trees + " has a different taxon set from the first tree");
                }
                String weight = writeTopology(out, tree, aliases);
                total += weight == null ? 1.0 : Double.parseDouble(weight);
                if (weight != null) weighted++;
            }
        }
        if (trees == 0) throw new VariantScoreAnalysis.Unavailable("Supply at least one complete Newick tree");
        if (!Double.isFinite(total)) throw new IOException("Total tree weight exceeds the finite range of consense");
        if (total == 0) throw new VariantScoreAnalysis.Unavailable("Provide at least one tree with a positive weight");
        return new Panel(aliases, trees, total, weighted);
    }

    // PHYLIP counts topology occurrences. Flatten the preorder nodes without recursion, preserving
    // child order, polytomies and the PHYLIP root weight while removing supports, lengths and annotations.
    private static String writeTopology(BufferedWriter out, NewickTree tree, Map<String,String> aliases) throws IOException {
        var nodes = tree.nodes();
        for (var node : nodes) {
            if (node.parent() >= 0 && nodes.get(node.parent()).children().get(0) != node.id()) out.write(',');
            if (!node.isLeaf()) {
                out.write('(');
                continue;
            }
            out.write(aliases.get(node.label()));
            var child = node;
            while (child.parent() >= 0) {
                var parent = nodes.get(child.parent());
                if (parent.children().get(parent.children().size() - 1) != child.id()) break;
                out.write(')');
                child = parent;
            }
        }
        String weight = PhylipConsensus.weightToken(tree);
        if (weight != null) out.write("[" + weight + "]");
        out.write(";\n");
        return weight;
    }

    private static String executable(Map<String,String> options) {
        Path installed = Path.of(System.getProperty("user.home"), ".local", "share", "omicsmatic", "phylip", "3.697", "consense");
        String fallback = Files.isExecutable(installed) ? installed.toString() : "consense";
        return FollowupSupport.executable(options.getOrDefault("executable",
                System.getenv().getOrDefault("OMICSMATIC_PHYLIP_CONSENSE", fallback)));
    }

    private static boolean hasVersion(Path file) throws IOException {
        if (!Files.isRegularFile(file)) return false;
        try (var lines = Files.lines(file)) {
            return lines.anyMatch(line -> line.strip().equals(VERSION));
        }
    }

    private static int invoke(String executable, Path work, Path menu, Path log, int timeout) throws Exception {
        Process process;
        try {
            process = new ProcessBuilder(executable).directory(work.toFile()).redirectInput(menu.toFile())
                    .redirectErrorStream(true).redirectOutput(log.toFile()).start();
        } catch (IOException e) {
            throw new VariantScoreAnalysis.Unavailable("Cannot start consense 3.697; supply --executable and its shared libraries. " + e.getMessage());
        }
        try {
            if (!process.waitFor(timeout, TimeUnit.SECONDS))
                throw new IOException("Original consense timed out. Inspect consense-console.txt and adjust --timeout-seconds");
            return process.exitValue();
        } finally {
            if (process.isAlive()) process.destroyForcibly();
        }
    }
}
