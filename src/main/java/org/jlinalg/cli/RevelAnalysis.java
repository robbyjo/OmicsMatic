/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.required;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Downstream analysis of supplied REVEL scores and published human study counts. */
final class RevelAnalysis {
    private static final String HELP = """
            revel route --input TSV --out NEW
                id gene consequence revel cadd_phred, one selected transcript per allele and gene
                Test REVEL >= 0.773 or CADD PHRED >= 28.1 on eligible consequences.
            revel benchmark --input TSV --score COLUMN --label COLUMN --out NEW
                [--unit COLUMN] [--group COLUMN] [--max-positives N]
                Supply raw REVEL (0 to 1) and 0/1 labels. Higher scores are positive.
            revel severity-odds --input TSV --out NEW
                phenotype model a b c d, one REVEL row per phenotype plus comparators
            Review WARNINGS.md. Exit 3 skips unavailable input. Exit 2 indicates invalid data or options.
            See docs/literature/revel.md. No predictor, clinical interpretation or complete burden mask.
            """;
    private static final BigDecimal REVEL = new BigDecimal("0.773"), CADD = new BigDecimal("28.1");
    private record Key(String id, String gene) {}
    private RevelAnalysis() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String mode = args[0];
            Set<String> allowed = switch (mode) {
                case "route", "severity-odds" -> Set.of("input", "out");
                case "benchmark" -> Set.of("input", "score", "label", "unit", "group", "max-positives", "out");
                default -> throw new IllegalArgumentException("Choose route, benchmark or severity-odds");
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return VariantScoreAnalysis.execute("revel", mode, opts, out, err, (dir, manifest, warnings) -> {
                warnings.add("Research only. Check transcript selection and score provenance before interpretation. "
                        + "This operation uses supplied annotations or counts. It cannot establish clinical significance.");
                if (mode.equals("route")) {
                    route(opts, dir, manifest, warnings);
                    return;
                }
                var pin = AnalysisFileSupport.input(opts, "input");
                manifest.put("input_sha256", pin.sha256());
                if (mode.equals("benchmark")) {
                    validateScores(pin.path(), opts);
                    VariantScoreBenchmarks.benchmark(pin.path(), dir, opts, warnings, true);
                    warnings.add("For P103 use capped_precision_average_precision with the all-case cohort. "
                            + "Check the positive cap and unit definitions. Diagnosed-only performance requires separate labels.");
                } else {
                    validateModels(pin.path());
                    VariantScoreBenchmarks.odds(pin.path(), dir, warnings);
                    warnings.add("Check the cell orientation in each table. Pairwise Wald comparisons use published "
                            + "counts and do not model dependence between predictors evaluated on the same subjects.");
                }
                pin.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See revel --help.");
            return 2;
        }
    }

    private static void validateModels(Path path) throws IOException {
        Map<String,Boolean> hasRevel = new LinkedHashMap<>();
        try (var tab = IntogenTables.open(path, List.of("phenotype", "model", "a", "b", "c", "d"))) {
            for (var row : tab) {
                VariantScoreBenchmarks.check(row);
                String trait = VariantScoreBenchmarks.field(row, "phenotype");
                hasRevel.merge(trait, row.get("model").equals("REVEL"), Boolean::logicalOr);
            }
        }
        if (hasRevel.isEmpty() || hasRevel.containsValue(false))
            throw new IOException("Supply a model named REVEL for each phenotype");
    }

    private static void validateScores(Path path, Map<String,String> opts) throws IOException {
        String name = required(opts, "score");
        if (name.toLowerCase(Locale.ROOT).contains("rank"))
            throw new IOException("Select a raw REVEL score instead of a rank");
        var columns = new ArrayList<>(List.of(name, required(opts, "label")));
        for (String key : List.of("unit", "group"))
            if (opts.containsKey(key)) columns.add(required(opts, key));
        if (new HashSet<>(columns).size() != columns.size())
            throw new IOException("Select distinct score, outcome and identifier columns");
        try (var tab = IntogenTables.open(path, columns)) {
            for (var row : tab) {
                VariantScoreBenchmarks.check(row);
                String raw = row.get(name);
                double value = VariantScoreAnalysis.score(raw);
                if (!Double.isNaN(value) && GwasCatalogTables.fraction(raw) == null)
                    throw new IOException("Expected a single REVEL score in [0,1] at row " + row.getRecordNumber());
            }
        }
    }

    private static String flag(GwasCatalogTables.Table t, String key, BigDecimal cutoff) throws IOException {
        String raw = t.field(key);
        if (raw.isEmpty() || raw.equals(".") || raw.equals("-") || raw.equals("NA")) return "NA";
        try {
            BigDecimal x = new BigDecimal(raw);
            if (x.signum() < 0 || (key.equals("revel") && x.compareTo(BigDecimal.ONE) > 0))
                throw t.invalid("Check range for " + key);
            return x.compareTo(cutoff) >= 0 ? "1" : "0";
        } catch (NumberFormatException e) {
            throw t.invalid("Provide one decimal " + key + " for the selected transcript");
        }
    }

    private static void route(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                              List<String> warnings) throws IOException {
        var data = new GwasCatalogTables(opts, manifest);
        var seen = new HashSet<Key>();
        var counts = new TreeMap<String,Integer>();
        int missing = 0;
        try (var t = data.open("input", "id", "gene", "consequence", "revel", "cadd_phred");
             var table = output(dir, "route.tsv", "id", "gene", "consequence", "revel", "cadd_phred",
                     "revel_pass", "cadd_pass", "route")) {
            while (t.next()) {
                var key = new Key(t.id("id"), t.id("gene"));
                if (!seen.add(key)) throw t.invalid("Repeated allele and gene. Select one transcript first");
                String term = t.id("consequence");
                boolean eligible = switch (term) {
                    case "missense_variant", "start_lost", "stop_lost",
                            "inframe_insertion", "inframe_deletion" -> true;
                    case "synonymous_variant", "other" -> false;
                    default -> throw t.invalid("Review consequence and supply one supported term or explicit other");
                };
                String r = flag(t, "revel", REVEL), c = flag(t, "cadd_phred", CADD);
                boolean unknown = r.equals("NA") || c.equals("NA");
                if (eligible && unknown) missing++;
                String decision = !eligible ? "ineligible"
                        : r.equals("1") || c.equals("1") ? "pass"
                        : unknown ? "unresolved" : "below";
                counts.merge(decision, 1, Integer::sum);
                table.printRecord(key.id(), key.gene(), term, t.field("revel"), t.field("cadd_phred"), r, c, decision);
            }
        }
        if (seen.isEmpty()) throw new IOException("No variant rows");
        data.check();
        manifest.put("route_counts", counts);
        manifest.put("eligible_with_missing_scores", missing);
        warnings.add("Score route only. Review consequence eligibility, LOFTEE and splice annotations separately. "
                + "Do not use this table as the complete study mask.");
        if (missing > 0) warnings.add(missing + " eligible rows lack at least one score. "
                + "Resolve missing annotations before treating unresolved rows as below threshold.");
    }
}
