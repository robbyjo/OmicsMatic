/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Human iTALK pair membership, measured panels and expression-table matching. */
final class ItalkCli {
    private ItalkCli() {}
    private static final String HELP = """
            italk reference --database italk.tsv [--study interactions.tsv] [--panel panel.tsv] --out NEW
                Without --study, emit distinct complete database pairs in first-occurrence order.
                With --study, keep study order and duplicates, including pairs absent from iTALK.
                Use a gene column in --panel to require both partner symbols. Check audit.tsv.
            italk top --input cells.tsv [--stat mean|median] [--percent 50] --out NEW
                Supply cell_type and one finite numeric column per gene. Read genes.tsv.
            italk find --database italk.tsv --input genes.tsv [--other genes.tsv]
                --kind mean|deg --class cytokine|checkpoint|"growth factor"|other --out NEW
                Use gene, cell_type and either exprs or logFC and q.value. Read matches.tsv.
            Export the six-column human table first. See docs/literature/italk.md.
            Check WARNINGS.md. Missing data skip with SKIP3 and malformed data fail with FAIL2.
            """;

    record Pair(String ligand, String receptor, String type, int row) {}
    private record Key(String ligand, String receptor) {}
    private static final Set<String> TYPES = Set.of("checkpoint", "cytokine", "growth factor", "other");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode = args[0];
            Set<String> allowed = switch (mode) {
                case "reference" -> Set.of("database", "study", "panel", "out");
                case "top" -> Set.of("input", "stat", "percent", "out");
                case "find" -> Set.of("database", "input", "other", "kind", "class", "out");
                default -> throw new IllegalArgumentException("Choose reference, top or find");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("italk", mode, opts, out, err, (dir, manifest, warnings) -> {
                warnings.add("Check gene symbols and input provenance. A matched pair alone does not demonstrate "
                        + "physical interaction or cell communication.");
                if (mode.equals("reference")) reference(opts, dir, manifest, warnings);
                else ItalkExpression.run(mode, opts, dir, manifest, warnings);
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See italk --help.");
            return 2;
        }
    }

    private static String symbol(GwasCatalogTables.Table t, String key) throws IOException {
        String value = t.id(key);
        if (value.equals(".") || value.contains(":")) throw t.invalid("Missing or ambiguous " + key);
        return value;
    }

    static List<Pair> readDatabase(GwasCatalogTables data, Map<String,Object> manifest,
                                   List<String> warnings) throws IOException {
        var pairs = new ArrayList<Pair>();
        int missing = 0;
        String ligand = "Ligand.ApprovedSymbol", receptor = "Receptor.ApprovedSymbol";
        try (var t = data.open("database", "Pair.Name", ligand, "Ligand.Name", receptor,
                "Receptor.Name", "Classification")) {
            while (t.next()) {
                String type = t.id("Classification");
                if (!TYPES.contains(type)) throw t.invalid("Unexpected iTALK class " + type);
                if (t.field(ligand).equals("NA") || t.field(receptor).equals("NA")) {
                    missing++;
                    continue;
                }
                pairs.add(new Pair(symbol(t, ligand), symbol(t, receptor), type, t.line - 1));
            }
        }
        manifest.put("incomplete_database_rows", missing);
        manifest.put("complete_database_rows", pairs.size());
        if (missing > 0) warnings.add("Excluded " + missing + " database rows with NA partner symbols. "
                + "Check the source release before comparing pair counts.");
        if (pairs.isEmpty()) throw new VariantScoreAnalysis.Unavailable("Supply a database with complete symbols");
        return pairs;
    }

    private static void reference(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                  List<String> warnings) throws IOException {
        var data = new GwasCatalogTables(opts, manifest);
        var database = readDatabase(data, manifest, warnings);
        var byPair = new LinkedHashMap<Key,List<Pair>>();
        for (Pair pair : database)
            byPair.computeIfAbsent(new Key(pair.ligand(), pair.receptor()), k -> new ArrayList<>()).add(pair);
        var panel = new HashSet<String>();
        if (opts.containsKey("panel")) {
            try (var t = data.open("panel", "gene")) {
                while (t.next())
                    if (!panel.add(symbol(t, "gene"))) throw t.invalid("Duplicate panel gene");
                if (panel.isEmpty()) throw t.invalid("Supply a nonempty panel");
            }
            manifest.put("panel_genes", panel.size());
        }
        var rows = new ArrayList<Key>();
        if (opts.containsKey("study")) {
            try (var t = data.open("study", "ligand", "receptor")) {
                while (t.next()) rows.add(new Key(symbol(t, "ligand"), symbol(t, "receptor")));
            }
            warnings.add("Study order and duplicates are retained. An exact iTALK match identifies overlap, "
                    + "not which database supplied the study row. Unmatched study pairs remain eligible.");
        } else rows.addAll(byPair.keySet());

        int retained = 0, supported = 0;
        var distinct = new HashSet<Key>();
        var measured = new HashSet<Key>();
        try (var out = output(dir, "interactions.tsv", "ligand", "receptor");
             var audit = output(dir, "audit.tsv", "row", "ligand", "receptor", "italk_rows", "classes", "retained");
             var evidence = output(dir, "database.tsv", "database_row", "ligand", "receptor", "class", "in_input", "retained")) {
            int row = 0;
            for (Key key : rows) {
                distinct.add(key);
                var matches = byPair.getOrDefault(key, List.of());
                var classes = new TreeSet<String>();
                for (Pair match : matches) classes.add(match.type());
                boolean keep = panel.isEmpty() || panel.contains(key.ligand()) && panel.contains(key.receptor());
                audit.printRecord(++row, key.ligand(), key.receptor(), matches.size(), String.join("|", classes), keep ? 1 : 0);
                if (keep) {
                    out.printRecord(key.ligand(), key.receptor());
                    retained++;
                    measured.add(key);
                }
            }
            for (Pair pair : database) {
                Key key = new Key(pair.ligand(), pair.receptor());
                evidence.printRecord(pair.row(), pair.ligand(), pair.receptor(), pair.type(),
                        distinct.contains(key) ? 1 : 0, measured.contains(key) ? 1 : 0);
            }
        }
        data.check();
        for (Key key : distinct) if (byPair.containsKey(key)) supported++;
        manifest.put("distinct_database_pairs", byPair.size());
        manifest.put("input_rows", rows.size());
        manifest.put("distinct_input_pairs", distinct.size());
        manifest.put("distinct_supported_pairs", supported);
        manifest.put("retained_rows", retained);
        manifest.put("distinct_retained_pairs", measured.size());
        if (retained == 0)
            throw new VariantScoreAnalysis.Unavailable("No complete pairs retained. Check panel coverage and exact symbols");
        if (retained < rows.size()) warnings.add("Panel excluded " + (rows.size() - retained)
                + " rows. Review assay coverage in audit.tsv before interpreting absence.");
    }
}
