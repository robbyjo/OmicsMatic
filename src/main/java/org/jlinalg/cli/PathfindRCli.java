/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.enrichment.PathfindR;
import org.jlinalg.enrichment.PathfindR.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** pathfindR 1.6.4 enrichment over raw scored networks or a pinned upstream greedy search. */
final class PathfindRCli {
    private PathfindRCli() {}

    static final String HELP = """
        enrichment-tools pathfindr --input STATS.tsv --pin EDGES.sif --gmt TERMS.gmt --out NEW
          (--networks NETWORKS.tsv | --search-jar ActiveSubnetworkSearch.jar [--iterations 10] [--timeout 600])
          [--aliases ALIASES.tsv] [--min-size 10] [--max-size 300] [--p-threshold 0.05]
          [--quantile 0.8] [--min-sig-fraction 0.02] [--adjust bonferroni] [--enrichment-threshold 0.05]
          Input columns are Gene.symbol, logFC and adj.P.Val. Supply one collection per analysis.
          Networks use iteration, score and comma-separated genes. Use --quantile -1 to disable score filtering.
          See docs/literature/pathfindr.md for the pinned search runtime, warnings and P032 study limitations.
        """;
    private static final String JAR_SHA256 = "789a8c9111e06f09b86218b1cfda8653679fb243cb5f8531b46f37c7ede8d8bb";

    static int run(String[] args, PrintStream out, PrintStream err) {
        // This dispatcher receives global no-config/no-log switches verbatim.
        String[] local = Arrays.stream(args).filter(x -> !x.equals("--no-log") && !x.equals("--no-config"))
                .toArray(String[]::new);
        var opts = FollowupSupport.options(local, Set.of("input", "pin", "gmt", "networks", "search-jar",
                "iterations", "timeout", "aliases", "min-size", "max-size", "p-threshold", "quantile",
                "min-sig-fraction", "adjust", "enrichment-threshold", "out"));
        return VariantScoreAnalysis.execute("enrichment-tools", "pathfindr", opts, out, err,
                (dir, meta, warnings) -> analyze(opts, dir, meta, warnings));
    }

    private static void analyze(Map<String,String> o, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws Exception {
        boolean search = o.containsKey("search-jar");
        if (search == o.containsKey("networks"))
            throw new IOException("Supply exactly one of --networks or --search-jar");
        if (!search && (o.containsKey("iterations") || o.containsKey("timeout")))
            throw new IOException("--iterations and --timeout require --search-jar");
        int min = FollowupSupport.integer(o, "min-size", 10, 1, Integer.MAX_VALUE);
        int max = FollowupSupport.integer(o, "max-size", 300, min, Integer.MAX_VALUE);
        double cutoff = probability(o, "p-threshold", 0.05);
        double quantile = FollowupSupport.number(o, "quantile", 0.8);
        if (quantile != -1 && (quantile < 0 || quantile > 1))
            throw new IOException("Use --quantile in [0,1] or -1");
        double fraction = probability(o, "min-sig-fraction", 0.02);
        double alpha = probability(o, "enrichment-threshold", 0.05);
        String adjust = o.getOrDefault("adjust", "bonferroni");
        if (!Set.of("bonferroni", "holm", "hochberg", "bh", "fdr", "by", "none")
                .contains(adjust.toLowerCase(Locale.ROOT)))
            throw new IOException("Choose bonferroni, holm, hochberg, BH, fdr, BY or none for --adjust");

        var files = new LinkedHashMap<String,Pin>();
        for (String key : List.of("input", "pin", "gmt", search ? "search-jar" : "networks"))
            files.put(key, input(o, key));
        if (o.containsKey("aliases")) files.put("aliases", input(o, "aliases"));
        files.forEach((key,pin) -> meta.put(key + "_sha256", pin.sha256()));
        if (search && !JAR_SHA256.equals(files.get("search-jar").sha256()))
            throw new IOException("Expected ActiveSubnetworkSearch.jar from pathfindR 1.6.4 with SHA-256 " + JAR_SHA256);
        Path scratch = Files.createDirectory(dir.resolve("search"));
        Path edges = scratch.resolve("graph.sif");
        var background = pin(files.get("pin").path(), edges);
        var terms = readTerms(files.get("gmt").path());
        if (terms.stream().noneMatch(t -> t.genes().size() >= min && t.genes().size() <= max))
            throw new IOException("No eligible terms. Check GMT and size bounds");
        List<Input> stats = new ArrayList<>();
        try (var table = open(files.get("input").path(), "Gene.symbol", "logFC", "adj.P.Val")) {
            for (var r : table)
                stats.add(new Input(symbol(field(r,"Gene.symbol")), number(field(r,"logFC"), "logFC"),
                        number(field(r,"adj.P.Val"), "adj.P.Val")));
        }
        List<Alias> aliases = new ArrayList<>();
        if (files.containsKey("aliases")) {
            try (var table = open(files.get("aliases").path(), "alias", "symbol")) {
                for (var r : table) aliases.add(new Alias(symbol(field(r,"alias")), symbol(field(r,"symbol"))));
            }
            if (aliases.isEmpty()) throw new IOException("Supply a nonempty ordered alias table");
        }
        var processed = PathfindR.process(stats, background, cutoff, aliases);
        var runs = search ? search(o, files.get("search-jar"), processed, edges, scratch, meta)
                          : readNetworks(files.get("networks").path());
        for (var run : runs) for (var network : run) for (String gene : network.genes())
            if (!background.contains(gene.toUpperCase(Locale.ROOT)))
                throw new IOException("Network member absent from PIN. Check identifiers and the network release");
        for (Pin pin : files.values()) pin.check();
        FollowupSupport.removeTree(scratch);
        var result = PathfindR.run(processed, background, terms, runs, min, max, quantile, fraction, adjust, alpha);

        meta.put("profile", "pathfindR 1.6.4");
        meta.put("search", search ? "ActiveSubnetworkSearch GR" : "supplied networks");
        meta.put("iterations", runs.size());
        meta.put("alias_source", aliases.isEmpty() ? "disabled" : "supplied");
        meta.put("input_genes", stats.size());
        meta.put("significant_rows", processed.significant());
        meta.put("mapped_genes", processed.genes().size());
        meta.put("unmapped", processed.unmapped());
        meta.put("duplicates", processed.duplicate());
        meta.put("p_floored", processed.floored());
        meta.put("pin_genes", background.size());
        meta.put("tested_terms", result.eligibleTerms());
        meta.put("min_size", min);
        meta.put("max_size", max);
        meta.put("p_threshold", cutoff);
        meta.put("quantile", quantile);
        meta.put("min_sig_fraction", fraction);
        meta.put("adjust", adjust);
        meta.put("enrichment_threshold", alpha);
        meta.put("enriched_terms", result.summary().size());
        meta.put("networks", result.filters().size());
        meta.put("retained", result.filters().stream().filter(Filter::retained).count());
        if (processed.unmapped() > 0)
            warnings.add(processed.unmapped() + " significant genes unmapped. Check the PIN and supply ordered --aliases if appropriate.");
        if (processed.floored() > 0)
            warnings.add(processed.floored() + " P values raised to 1e-13 to match pathfindR.");
        if (processed.duplicate() > 0)
            warnings.add("Repeated gene symbols. Retained the first smallest P value per symbol. Check the input cohort.");
        if (result.summary().isEmpty())
            warnings.add("No enriched terms. Check mapping, retained networks, size limits and adjusted P values.");
        if (result.summary().stream().anyMatch(row -> !Double.isFinite(row.fold())))
            warnings.add("Undefined fold enrichment. Check term membership in the PIN before using these results.");
        write(dir, processed, runs, result);
    }

    private static double probability(Map<String,String> o, String key, double fallback) throws IOException {
        double value = FollowupSupport.number(o, key, fallback);
        if (value < 0 || value > 1) throw new IOException("Use --" + key + " in [0,1]");
        return value;
    }

    private static String symbol(String value) throws IOException {
        if (value.isEmpty() || value.codePoints().anyMatch(Character::isWhitespace))
            throw new IOException("Supply gene symbols without whitespace");
        return value;
    }

    private static Set<String> pin(Path source, Path edges) throws IOException {
        var genes = new LinkedHashSet<String>();
        try (var in = FollowupSupport.textReader(source);
             var out = Files.newBufferedWriter(edges)) {
            String line;
            while ((line = in.readLine()) != null) {
                String[] fields = line.split("\t", -1);
                if (fields.length != 3 || !fields[1].equals("pp"))
                    throw new IOException("Use headerless tab-separated SIF with pp in column two");
                String left = symbol(fields[0]).toUpperCase(Locale.ROOT);
                String right = symbol(fields[2]).toUpperCase(Locale.ROOT);
                genes.add(left);
                genes.add(right);
                out.write(left + "\tpp\t" + right + "\n");
            }
        }
        return genes;
    }

    private static List<Term> readTerms(Path gmt) throws IOException {
        var terms = new ArrayList<Term>();
        var ids = new HashSet<String>();
        try (var in = FollowupSupport.textReader(gmt)) {
            String line;
            while ((line = in.readLine()) != null) {
                String[] fields = line.split("\t", -1);
                if (fields.length < 3 || !ids.add(fields[0]))
                    throw new IOException("Use unique GMT identifiers, descriptions and at least one member");
                terms.add(new Term(fields[0], fields[1], Arrays.asList(fields).subList(2, fields.length)));
            }
        }
        return terms;
    }

    private static List<List<Network>> readNetworks(Path file) throws IOException {
        var runs = new ArrayList<List<Network>>();
        boolean empty = false;
        try (var table = open(file, "iteration", "score", "genes")) {
            for (var row : table) {
                int n = positive(field(row, "iteration"), "iteration");
                String score = field(row, "score"), names = field(row, "genes");
                if (n == runs.size() + 1) {
                    runs.add(new ArrayList<>());
                    empty = false;
                }
                if (n != runs.size() || empty)
                    throw new IOException("Keep iterations together and number them consecutively from one");
                if (score.equals("NA") && names.equals("NA") && runs.get(n-1).isEmpty()) {
                    empty = true;
                    continue;
                }
                var genes = new ArrayList<String>();
                for (String name : names.split(",", -1))
                    genes.add(symbol(name.replace("%2C", ",").replace("%25", "%")));
                runs.get(n-1).add(new Network(number(score, "score"), genes));
            }
        }
        return runs;
    }

    private static List<List<Network>> search(Map<String,String> o, Pin jar, Processed data, Path edges,
                                              Path scratch, Map<String,Object> meta) throws Exception {
        int iterations = FollowupSupport.integer(o, "iterations", 10, 1, Integer.MAX_VALUE);
        int seconds = FollowupSupport.integer(o, "timeout", 600, 1, 86400);
        Path java = Path.of(System.getProperty("java.home"), "bin", File.separatorChar == '\\' ? "java.exe" : "java");
        Path local = Files.copy(jar.path(), scratch.resolve("engine.jar"));
        if (!JAR_SHA256.equals(FollowupSupport.hash(local))) throw new IOException("Search JAR changed during copy");
        Path score = scratch.resolve("input.tsv");
        try (var out = Files.newBufferedWriter(score)) {
            for (Gene row : data.genes())
                out.write(row.gene().toUpperCase(Locale.ROOT) + "\t" + row.p() + "\n");
        }
        meta.put("timeout_per_iteration", seconds);
        meta.put("java_version", System.getProperty("java.version"));
        meta.put("search_input_sha256", FollowupSupport.hash(score));
        var command = List.of(java.toString(), "-Xss4m", "-Xmx2g", "-jar", local.toAbsolutePath().toString(),
                "-sif=" + edges.toAbsolutePath(), "-sig=" + score.toAbsolutePath(), "-method=GR",
                "-saTemp0=1", "-saTemp1=0.01", "-saIter=10000", "-geneInitProb=0.1", "-gaPop=400",
                "-gaIter=200", "-gaThread=5", "-gaCrossover=1", "-gaMut=0", "-grMaxDepth=1",
                "-grSearchDepth=1", "-grOverlap=0.5", "-grSubNum=1000");
        var runs = new ArrayList<List<Network>>();
        for (int i = 0; i < iterations; i++) {
            Path dir = Files.createDirectory(scratch.resolve("iteration-" + (i+1)));
            Path file = dir.resolve("resultActiveSubnetworkSearch.txt");
            int status = process(command, dir.resolve("search.log"), dir, seconds);
            if (status != 0 || !Files.isRegularFile(file))
                throw new IOException("Greedy search failed at iteration " + (i+1) + " (exit " + status
                        + "). Check PIN symbols, input values and available memory");
            var networks = new ArrayList<Network>();
            try (var in = Files.newBufferedReader(file)) {
                String line;
                while ((line = in.readLine()) != null) {
                    String[] fields = line.stripTrailing().split("\\s", -1);
                    if (fields.length < 2) throw new IOException("Malformed greedy search result");
                    networks.add(new Network(number(fields[0], "score"),
                            Arrays.asList(fields).subList(1, fields.length)));
                }
            }
            runs.add(networks);
        }
        return runs;
    }

    private static void write(Path dir, Processed processed, List<List<Network>> runs, Result result)
            throws IOException {
        try (var rows = output(dir, "processed.tsv", "old_GENE", "GENE", "CHANGE", "P_VALUE")) {
            for (Gene row : processed.genes()) rows.printRecord(row.original(), row.gene(), row.change(), row.p());
        }
        try (var rows = output(dir, "networks.tsv", "iteration", "score", "genes")) {
            int index = 0;
            for (var run : runs) {
                index++;
                if (run.isEmpty()) rows.printRecord(index, "NA", "NA");
                for (Network row : run) {
                    var names = new StringJoiner(",");
                    for (String gene : row.genes()) names.add(gene.replace("%", "%25").replace(",", "%2C"));
                    rows.printRecord(index, row.score(), names);
                }
            }
        }
        try (var rows = output(dir, "filters.tsv", "iteration", "network", "score", "threshold", "hits", "retained")) {
            for (Filter f : result.filters())
                rows.printRecord(f.iteration(), f.network(), f.score(), f.threshold(), f.hits(), f.retained());
        }
        try (var rows = output(dir, "hits.tsv", "iteration", "network", "ID", "Fold_Enrichment", "p_value", "adj_p",
                "non_Signif_Snw_Genes")) {
            for (Hit h : result.hits())
                rows.printRecord(h.iteration(), h.network(), h.id(), h.fold(), h.p(), h.adjP(), String.join(", ", h.nonsig()));
        }
        try (var rows = output(dir, "iterations.tsv", "iteration", "network", "ID", "Fold_Enrichment", "p_value", "adj_p",
                "non_Signif_Snw_Genes", "support")) {
            for (Iteration row : result.iterations()) {
                Hit h = row.best();
                rows.printRecord(h.iteration(), h.network(), h.id(), h.fold(), h.p(), h.adjP(),
                        String.join(", ", h.nonsig()), row.support());
            }
        }
        try (var rows = output(dir, "summary.tsv", "ID", "Term_Description", "Fold_Enrichment", "occurrence",
                "support", "lowest_p", "highest_p", "Up_regulated", "Down_regulated", "non_Signif_Snw_Genes")) {
            for (Summary row : result.summary())
                rows.printRecord(row.id(), row.description(), row.fold(), row.occurrence(), row.support(),
                        row.lowestP(), row.highestP(), String.join(", ", row.up()), String.join(", ", row.down()),
                        String.join(", ", row.nonsig()));
        }
    }
}
