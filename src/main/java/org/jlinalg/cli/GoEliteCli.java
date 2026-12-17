/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Select nonredundant GO terms from one human MAPPFinder over-representation analysis. */
final class GoEliteCli {
    private GoEliteCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help")) {
            out.println("""
                    go-elite prune --terms ORA.txt --paths built_go_paths.txt --out NEW
                      [--method z-score|gene|combination] [--min-changed 3]
                      [--min-z 1.96] [--max-p 0.05] [--max-members 100000]
                    Supply one human GO-Elite ORA table and the corresponding AltAnalyze GO path index.
                    Filters use raw P < max-p and Z > min-z. Both count limits include equality.
                    Review elite.tsv, decisions.tsv and any WARNINGS.md. Missing file SKIP3, invalid input FAIL2.
                    The article did not report pruning cutoffs. See docs/literature/go-elite.md.""");
            return 0;
        }
        try {
            if (!"prune".equals(args[0])) throw new IllegalArgumentException("Select prune");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("terms", "paths", "out", "method", "min-changed", "min-z", "max-p", "max-members"));
            return VariantScoreAnalysis.execute("go-elite", "prune", opts, out, err,
                    (dir, meta, warnings) -> analyze(opts, dir, meta, warnings));
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See go-elite --help.");
            return 2;
        }
    }

    private static final Pattern ID = Pattern.compile("GO:[0-9]{7}");
    private static final Pattern BARE = Pattern.compile("[0-9]{7}");
    private static final Pattern PATH = Pattern.compile("(?:0|[1-9][0-9]*)(?:\\.(?:0|[1-9][0-9]*))*");
    private static final String HEADER = "Ontology-ID\tOntology Name\tOntology Type\tNumber Changed\tNumber Measured"
            + "\tNumber in Ontology\tPercent Changed\tPercent Present\tZ Score\tPermuteP\tAdjustedP";

    private record Settings(String method, int minChanged, int maxMembers, double minZ, double maxP) {
        double score(double z, int changed) {
            return switch (method) {
                case "gene" -> changed;
                case "combination" -> changed == 0 ? 0 : z * (Math.log(changed) / Math.log(2));
                default -> z;
            };
        }

        String filter(int changed, int members, double z, double p) {
            if (changed < minChanged) return "below_min_changed";
            if (members > maxMembers) return "above_max_members";
            if (z <= minZ) return "z_cutoff";
            if (p >= maxP) return "p_cutoff";
            return "passed";
        }
    }

    private record Term(String id, double z, double score, String filter, int order, String[] fields) {}
    private record Results(String[] header, Map<String, Term> terms) {}

    private static Results readTerms(Pin source, Settings cfg) throws IOException {
        var terms = new LinkedHashMap<String, Term>();
        String[] header = null;
        try (var in = FollowupSupport.textReader(source.path())) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank()) continue;
                if (header == null) {
                    if (!line.startsWith("Ontology-ID\t")) continue;
                    if (!line.equals(HEADER) && !line.equals(HEADER.replace("PermuteP", "FisherExactP")))
                        throw new IOException("Use the original 11 GO-Elite ontology columns including PermuteP or FisherExactP");
                    header = line.split("\t");
                    continue;
                }
                String[] r = line.split("\t", -1);
                if (r.length != 11 || !ID.matcher(r[0]).matches() || r[1].isBlank() || r[2].isBlank())
                    throw new IOException("Check GO:nnnnnnn, name, type and the 11 fields for " + r[0]);
                int changed = "0".equals(r[3]) ? 0 : positive(r[3], "Number Changed");
                int members = positive(r[5], "Number in Ontology");
                if (changed > members) throw new IOException("Number Changed exceeds term size for " + r[0]);
                double z = number(r[8], "Z Score"), p = number(r[9], header[9]);
                if (p < 0 || p > 1) throw new IOException("Raw probability outside [0,1] for " + r[0]);
                double score = cfg.score(z, changed);
                if (!Double.isFinite(score)) throw new IOException("Ranking score overflow for " + r[0]);
                var term = new Term(r[0], z, score, cfg.filter(changed, members, z, p), terms.size(), r);
                if (terms.putIfAbsent(term.id, term) != null) throw new IOException("Duplicate term " + term.id);
            }
        }
        if (terms.isEmpty()) throw new IOException("Supply the MAPPFinder Ontology-ID header and at least one result");
        return new Results(header, terms);
    }

    private static final class Node {
        final Term term;
        final List<Node> children = new ArrayList<>();
        int leaves;
        double max;
        long firstLeaf;
        Node(Term term, int pathOrder) {
            this.term = term;
            firstLeaf = ((long) term.order << 32) | pathOrder;
        }
    }

    private static List<Node> forest(Pin index, Map<String, Term> terms, Map<String, Integer> occurrences)
            throws IOException {
        var passed = new LinkedHashMap<String, Node>();
        try (var table = open(index.path(), "Path", "ontology_id")) {
            for (var row : table) {
                String id = field(row, "ontology_id");
                if (BARE.matcher(id).matches()) id = "GO:" + id;
                Term term = terms.get(id);
                if (term == null) continue;
                String path = field(row, "Path");
                if (!PATH.matcher(path).matches() || path.chars().filter(c -> c == '.').count() > 255)
                    throw new IOException("Use dotted nonnegative GO path indexes for " + id);
                occurrences.merge(id, 1, Integer::sum);
                if (term.filter.equals("passed") && passed.putIfAbsent(path, new Node(term, passed.size())) != null)
                    throw new IOException("Repeated passing ontology path " + path);
            }
        }
        if (occurrences.isEmpty()) throw new IOException("No GO identifiers matched. Check the database version and path index");
        // Keep the nearest passing prefix, crossing filtered or absent intermediate terms.
        var roots = new ArrayList<Node>();
        for (var e : passed.entrySet()) {
            Node parent = null;
            String path = e.getKey();
            for (int i = path.lastIndexOf('.'); i > 0; i = path.lastIndexOf('.', i - 1)) {
                Node ancestor = passed.get(path.substring(0, i));
                if (ancestor != null && ancestor.term.id.equals(e.getValue().term.id))
                    throw new IOException("A GO ID is its own ancestor at " + path);
                if (parent == null) parent = ancestor;
            }
            if (parent == null) roots.add(e.getValue());
            else parent.children.add(e.getValue());
        }
        return roots;
    }

    private static void measure(Node n) {
        n.leaves = n.children.isEmpty() ? 1 : 0;
        if (!n.children.isEmpty()) n.firstLeaf = Long.MAX_VALUE;
        n.max = n.term.score;
        for (Node c : n.children) {
            measure(c);
            n.firstLeaf = Math.min(n.firstLeaf, c.firstLeaf);
            n.max = Math.max(n.max, c.max);
            n.leaves += c.leaves;
        }
    }

    private static void descendants(Node n, Set<String> ids) {
        for (Node c : n.children) {
            ids.add(c.term.id);
            descendants(c, ids);
        }
    }

    private static final class Pruning {
        final Set<String> elected = new HashSet<>();
        final Set<String> excluded = new HashSet<>();

        boolean repeatedTail;

        void visit(List<Node> roots) {
            // buildOrderedTree groups branches by the first passing leaf in input order.
            // collapse_tree emits dominating parents before child winners and standalone leaves.
            Comparator<Node> byLeaf = Comparator.comparingLong(n -> n.firstLeaf);
            roots.sort(byLeaf);
            var queue = new ArrayDeque<>(roots);
            var chains = new ArrayList<Node>();
            var terminals = new HashSet<String>();
            while (!queue.isEmpty()) {
                Node node = queue.remove();
                if (node.children.isEmpty()) terminals.add(node.term.id);
                else if (node.term.score >= node.max) {
                    elected.add(node.term.id);
                    descendants(node, excluded);
                } else if (node.leaves > 1) {
                    node.children.sort(byLeaf);
                    queue.addAll(node.children);
                } else chains.add(node);
            }
            for (Node node : chains) {
                // An unbranched tail is compared as one tuple list. A tie favors the deeper path.
                Node best = node;
                var tail = new TreeSet<String>();
                for (Node n = node; !n.children.isEmpty();) {
                    n = n.children.get(0);
                    tail.add(n.term.id);
                    if (n.term.score >= best.term.score) best = n;
                }
                // link_goid drops the first related list when its first sorted ID is the winner.
                boolean firstWin = elected.add(best.term.id);
                if (!firstWin && tail.size() > 1) repeatedTail = true;
                if (!firstWin || !tail.first().equals(best.term.id)) {
                    tail.remove(best.term.id);
                    excluded.addAll(tail);
                }
            }
            elected.addAll(terminals);
        }
    }

    private static void analyze(Map<String, String> opts, Path dir, Map<String, Object> meta, List<String> warnings)
            throws IOException {
        var cfg = new Settings(opts.getOrDefault("method", "z-score"),
                FollowupSupport.integer(opts, "min-changed", 3, 1, Integer.MAX_VALUE),
                FollowupSupport.integer(opts, "max-members", 100000, 1, Integer.MAX_VALUE),
                FollowupSupport.number(opts, "min-z", 1.96), FollowupSupport.number(opts, "max-p", 0.05));
        if (!Set.of("z-score", "gene", "combination").contains(cfg.method))
            throw new IOException("Choose z-score, gene or combination");
        if (cfg.minZ < 0 || cfg.maxP < 0 || cfg.maxP > 1 || cfg.maxMembers < cfg.minChanged)
            throw new IOException("Require min-z >= 0, max-p in [0,1], max-members >= min-changed");

        Pin source = input(opts, "terms"), index = input(opts, "paths");
        Results data = readTerms(source, cfg);
        var occurrences = new HashMap<String, Integer>();
        var roots = forest(index, data.terms, occurrences);
        var pruning = new Pruning();
        for (Node root : roots) measure(root);
        pruning.visit(roots);

        var selected = new ArrayList<Term>();
        int passed = 0, unmatched = data.terms.size() - occurrences.size();
        try (var audit = output(dir, "decisions.tsv", "ontology_id", "paths", "score", "decision")) {
            for (Term t : data.terms.values()) {
                int paths = occurrences.getOrDefault(t.id, 0);
                String decision = paths == 0 ? "no_path" : t.filter;
                if (decision.equals("passed")) {
                    passed++;
                    if (pruning.excluded.contains(t.id)) decision = "excluded_related";
                    else if (!pruning.elected.contains(t.id)) decision = "pruned";
                    else {
                        decision = "elite";
                        selected.add(t);
                    }
                }
                audit.printRecord(t.id, paths, t.fields[3].equals("0") && cfg.method.equals("combination")
                        ? "NA" : t.score, decision);
            }
        }
        selected.sort(Comparator.comparingDouble(Term::z).thenComparing(Term::id).reversed());
        try (var table = output(dir, "elite.tsv", data.header)) {
            for (Term t : selected) table.printRecord((Object[]) t.fields);
        }
        if (pruning.repeatedTail) warnings.add("A GO term won on several paths. Preserve input order when comparing "
                + "related-term exclusions with historical GO-Elite runtimes.");
        if (unmatched > 0) warnings.add("Terms with no path = " + unmatched
                + ". Check the ontology release and inspect no_path in decisions.tsv.");
        if (selected.isEmpty()) warnings.add("No terms retained. Review decisions.tsv, thresholds and the matching ontology build.");
        meta.put("terms_sha256", source.sha256());
        meta.put("paths_sha256", index.sha256());
        meta.put("method", cfg.method);
        meta.put("min_changed", cfg.minChanged);
        meta.put("max_members", cfg.maxMembers);
        meta.put("min_z", cfg.minZ);
        meta.put("max_p", cfg.maxP);
        meta.put("input_terms", data.terms.size());
        meta.put("terms_without_paths", unmatched);
        meta.put("passing_terms", passed);
        meta.put("retained_terms", selected.size());
        source.check();
        index.check();
    }
}
