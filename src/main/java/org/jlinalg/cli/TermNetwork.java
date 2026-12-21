/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Build an undirected network from the gene lists supplied for enriched GO terms. */
final class TermNetwork {
    private static final String HELP = """
            term-network --input terms.tsv --clusters N --threshold X --adjusted Benjamini --out NEW
            TSV columns: cluster Term Count Genes and the chosen Benjamini, Bonferroni or FDR column.
            Use GO:1234567~description and comma-separated gene identifiers. Ranks start at one.
            Include ranks up to N. Connect terms only when Jaccard overlap is strictly greater than X.
            Open network.svg, inspect the interactive network.html or import network.cyjs.
            Review WARNINGS.md and summary.tsv. Exit 3 skips absent inputs. Exit 2 flags invalid data.
            See docs/literature/term-network.md.
            """;

    static final class Node {
        final String id, label;
        final BigDecimal p;
        final Set<String> genes;
        final SortedSet<Integer> ranks = new TreeSet<>();
        int degree;
        double diameter, x, y;
        String color;

        Node(String id, String label, BigDecimal p, Set<String> genes) {
            this.id = id;
            this.label = label;
            this.p = p;
            this.genes = genes;
        }
        int rank() { return ranks.first(); }
        String clusters() { return String.join(",", ranks.stream().map(Object::toString).toList()); }
    }

    record Edge(Node source, Node target, int shared, int union) {
        double jaccard() { return shared / (double) union; }
        double width() { return 4 * jaccard(); }
    }

    private TermNetwork() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || args[0].equals("help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("input", "clusters", "threshold", "adjusted", "out"));
            return VariantScoreAnalysis.execute("term-network", "overlap", opts, out, err, (dir, manifest, warnings) -> {
                String column = FollowupSupport.required(opts, "adjusted");
                if (!Set.of("Benjamini", "Bonferroni", "FDR").contains(column))
                    throw new IOException("Specify Benjamini, Bonferroni or FDR in --adjusted");
                int limit = GwasCatalogTables.pos(FollowupSupport.required(opts, "clusters"));
                if (limit < 1) throw new IOException("--clusters requires a positive maximum cluster rank");
                BigDecimal threshold = GwasCatalogTables.fraction(FollowupSupport.required(opts, "threshold"));
                if (threshold == null) throw new IOException("--threshold requires a fraction in [0,1]");
                manifest.put("adjusted_column", column);
                manifest.put("max_cluster_rank", limit);
                manifest.put("jaccard_strictly_greater_than", threshold.toString());
                var inputs = new GwasCatalogTables(opts, manifest);
                var nodes = read(inputs, column, limit, manifest);
                generate(dir, nodes, column, threshold, warnings);
                inputs.check();
            });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See term-network --help.");
            return 2;
        }
    }

    private static List<Node> read(GwasCatalogTables inputs, String column, int limit,
                                   Map<String,Object> manifest) throws IOException {
        Map<String,Node> terms = new TreeMap<>();
        int selected = 0, rows = 0;
        try (var t = inputs.open("input", "cluster", "Term", "Count", "Genes", column)) {
            while (t.next()) {
                rows++;
                int rank = GwasCatalogTables.pos(t.id("cluster"));
                if (rank < 1) throw t.invalid("Use positive integer cluster ranks");
                if (rank > limit) continue;
                selected++;
                String[] fields = t.id("Term").split("~", 2);
                if (fields.length != 2 || !fields[0].matches("GO:[0-9]{7}") || fields[1].isBlank()
                        || fields[1].chars().anyMatch(Character::isISOControl))
                    throw t.invalid("Expected GO:1234567~description");
                BigDecimal p = GwasCatalogTables.fraction(t.field(column));
                if (p == null || p.doubleValue() <= 0)
                    throw t.invalid("Supply a positive, representable " + column + " probability at most 1");
                var genes = new HashSet<String>();
                for (String g : t.field("Genes").split(",", -1)) {
                    String gene = g.strip();
                    if (gene.isEmpty() || !genes.add(gene))
                        throw t.invalid("Blank or duplicate member in " + fields[0]);
                }
                if (genes.size() != GwasCatalogTables.pos(t.id("Count")))
                    throw t.invalid("Count differs from the number of distinct genes for " + fields[0]);
                var node = terms.computeIfAbsent(fields[0], key -> new Node(key, fields[1], p, genes));
                if (!node.genes.equals(genes) || !node.label.equals(fields[1]) || node.p.compareTo(p) != 0)
                    throw t.invalid("Conflicting name, membership or adjusted P for " + node.id);
                if (!node.ranks.add(rank)) throw t.invalid("Repeated GO identifier within cluster " + rank);
            }
        }
        if (terms.isEmpty()) throw new VariantScoreAnalysis.Unavailable("No GO terms in the requested ranks");
        manifest.put("input_rows", rows);
        manifest.put("selected_rows", selected);
        manifest.put("distinct_terms", terms.size());
        return new ArrayList<>(terms.values());
    }

    private static void generate(Path dir, List<Node> nodes, String column, BigDecimal threshold,
                                 List<String> warnings) throws IOException {
        // An inverted index accumulates only nonzero intersections, one source at a time.
        var index = new HashMap<String,List<Integer>>();
        for (int i = 0; i < nodes.size(); i++)
            for (String gene : nodes.get(i).genes)
                index.computeIfAbsent(gene, k -> new ArrayList<>()).add(i);
        List<Edge> edges = new ArrayList<>();
        long pairs = nodes.size() * (nodes.size() - 1L) / 2;
        long ties = threshold.signum() == 0 ? pairs : 0;
        for (int i = 0; i < nodes.size(); i++) {
            Node source = nodes.get(i);
            Map<Integer,Integer> overlap = new TreeMap<>();
            for (String gene : source.genes)
                for (int j : index.get(gene)) if (j > i) overlap.merge(j, 1, Integer::sum);
            for (var entry : overlap.entrySet()) {
                Node target = nodes.get(entry.getKey());
                int shared = entry.getValue();
                int union = source.genes.size() + target.genes.size() - shared;
                int comparison = BigDecimal.valueOf(shared).compareTo(threshold.multiply(BigDecimal.valueOf(union)));
                if (threshold.signum() == 0) ties--;
                if (comparison == 0) ties++;
                if (comparison <= 0) continue;
                source.degree++;
                target.degree++;
                edges.add(new Edge(source, target, shared, union));
            }
        }
        long isolated = nodes.stream().filter(n -> n.degree == 0).count();
        warnings.add("Check the selected " + column + " values, enrichment background and gene identifiers. "
                + "Node area increases with negative log10 adjusted P. Positions describe layout only. "
                + "The study did not specify the exact adjustment column or layout.");
        if (nodes.stream().anyMatch(n -> n.ranks.size() > 1))
            warnings.add("Repeated terms use the lowest cluster rank for color. Review all ranks in nodes.tsv.");
        if (nodes.stream().anyMatch(n -> n.rank() > 10))
            warnings.add("Colors repeat after ten ranks. Confirm cluster numbers in the term labels and nodes.tsv.");
        if (ties > 0) warnings.add("Excluded " + ties + " pairs exactly on the strict overlap threshold.");
        if (isolated > 0) warnings.add("Retained " + isolated + " isolated terms. Check the rank and overlap cutoffs.");
        if (edges.isEmpty()) warnings.add("No qualifying links. Skip conclusions about connectivity.");
        TermNetworkView.write(dir, nodes, edges, column, threshold, isolated);
        try (var table = output(dir, "nodes.tsv", "id", "label", "cluster", "clusters", "adjusted_p",
                     "genes", "degree", "diameter", "color", "x", "y");
             var links = output(dir, "edges.tsv", "source", "target", "shared", "union", "jaccard", "width");
             var summary = output(dir, "summary.tsv", "nodes", "pairs", "edges", "isolates", "on_threshold",
                     "threshold", "adjusted")) {
            for (Node n : nodes)
                table.printRecord(n.id, n.label, n.rank(), n.clusters(), n.p.toString(), n.genes.size(),
                        n.degree, n.diameter, n.color, n.x, n.y);
            for (Edge e : edges)
                links.printRecord(e.source.id, e.target.id, e.shared, e.union, e.jaccard(), e.width());
            summary.printRecord(nodes.size(), pairs, edges.size(), isolated, ties, threshold.toString(), column);
        }
    }
}
