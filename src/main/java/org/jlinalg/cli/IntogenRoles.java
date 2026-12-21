/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** P042 statistical review of aggregate estimates. No cohort fitting or implicit manual curation. */
final class IntogenRoles {
    private IntogenRoles() {}
    static final String HELP = """
        intogen roles --dndscv sel_cv.tsv [--combined stouffer.tsv] [--review decisions.tsv] --out NEW
        intogen roles --combined combined-with-ratios.tsv [--review decisions.tsv] --out NEW
          P042 signed distance from wmis_cv and wnon_cv. Supply gene_name in dNdScv tables,
          SYMBOL and QVALUE_stouffer_w in combined tables. Optional n_mis and n_non enable
          the separate v2023 role. Reviews require SYMBOL, decision (KEEP/EXCLUDE) and reason.
          Read roles.tsv and WARNINGS.md. Only explicit reviewed keeps enter retained.tsv.
        intogen p111-selection --dndscv grouped.tsv --out NEW
          Check group, gene_name, n_syn, n_mis, n_non, n_spl, n_ind and qglobal_cv.
          Compare all four count policies in selection.tsv and patterns.tsv.
        """;

    private record Ratios(String mis, String non, String nMis, String nNon) {}
    private record Review(String decision, String reason) {}
    private static final String[] COLUMNS = {"SYMBOL", "source", "wmis_cv", "wnon_cv", "n_mis", "n_non",
            "distance", "paper_role", "direction_conflict", "intogen_role", "QVALUE_stouffer_w",
            "q_status", "decision", "reason", "disposition"};

    static String label(CSVRecord row, String column) throws IOException {
        String text = PhmTables.field(row, column);
        if (!text.equals(text.strip()) || text.chars().anyMatch(Character::isISOControl)
                || text.equals("NA") || text.equals("."))
            throw new IOException("Invalid " + column + " at row " + row.getRecordNumber());
        return text;
    }

    static double nonnegative(String text, String column) throws IOException {
        double value = IntogenTables.numeric(text);
        if (Double.isFinite(value) && value < 0)
            throw new IOException("Negative " + column + " value " + text);
        return value;
    }

    static double qValue(String text, String column) throws IOException {
        double q = nonnegative(text, column);
        if (Double.isFinite(q) && q > 1) throw new IOException(column + " must be in [0,1]");
        return q;
    }

    static double count(String text, String column) throws IOException {
        double n = nonnegative(text, column);
        if (Double.isFinite(n) && (n != Math.rint(n) || n > Integer.MAX_VALUE))
            throw new IOException("Expected a nonnegative integer in " + column + ", found " + text);
        return n;
    }

    private static void read(Path file, boolean combined, boolean withRatios,
                             Map<String,String> q, Map<String,Ratios> estimates) throws IOException {
        String id = combined ? "SYMBOL" : "gene_name";
        var required = new ArrayList<>(List.of(id));
        if (combined) required.add("QVALUE_stouffer_w");
        if (withRatios) required.addAll(List.of("wmis_cv", "wnon_cv"));
        try (var table = IntogenTables.open(file, required)) {
            var columns = table.getHeaderNames();
            if (!withRatios && (columns.contains("wmis_cv") || columns.contains("wnon_cv")))
                throw new IOException("Supply ratios once, either inline or via --dndscv");
            boolean counts = columns.contains("n_mis");
            if (withRatios && counts != columns.contains("n_non"))
                throw new IOException("Supply both n_mis and n_non or omit both");
            var seen = new HashSet<String>();
            for (var row : table) {
                String symbol = label(row, id);
                if (!seen.add(symbol)) throw new IOException("Duplicate " + id + " in " + file + " for " + symbol);
                if (combined) q.put(symbol, row.get("QVALUE_stouffer_w"));
                if (withRatios) estimates.put(symbol, new Ratios(row.get("wmis_cv"), row.get("wnon_cv"),
                        counts ? row.get("n_mis") : "NA", counts ? row.get("n_non") : "NA"));
            }
            if (seen.isEmpty()) throw new IOException("No rows in " + file);
        }
    }

    private static Map<String,Review> reviews(Map<String,String> opts, Map<String,String> q) throws IOException {
        var result = new HashMap<String,Review>();
        if (!opts.containsKey("review")) return result;
        try (var table = IntogenTables.open(IntogenCli.file(opts, "review"), List.of("SYMBOL", "decision", "reason"))) {
            for (var row : table) {
                String symbol = label(row, "SYMBOL"), decision = label(row, "decision");
                double value = qValue(q.getOrDefault(symbol, "NA"), "QVALUE_stouffer_w");
                if (!Double.isFinite(value) || value >= .1)
                    throw new IOException("Review requires a matched combined q below 0.10 for " + symbol);
                if (!Set.of("KEEP", "EXCLUDE").contains(decision))
                    throw new IOException("Use KEEP or EXCLUDE for " + symbol);
                if (result.put(symbol, new Review(decision, label(row, "reason"))) != null)
                    throw new IOException("Repeated review for " + symbol);
            }
        }
        return result;
    }

    static Map<String,Object> run(Map<String,String> opts, Path out) throws IOException {
        var q = new LinkedHashMap<String,String>();
        var estimates = new LinkedHashMap<String,Ratios>();
        boolean separate = opts.containsKey("dndscv");
        if (!separate && !opts.containsKey("combined"))
            throw new IOException("Supply --dndscv or --combined with inline ratios");
        if (opts.containsKey("combined")) read(IntogenCli.file(opts, "combined"), true, !separate, q, estimates);
        if (separate) read(IntogenCli.file(opts, "dndscv"), false, true, q, estimates);
        var reviews = reviews(opts, q);
        var symbols = new LinkedHashSet<>(q.keySet());
        symbols.addAll(estimates.keySet());
        var dispositions = new TreeMap<String,Integer>();
        int conflicts = 0, ties = 0, missing = 0, noTier = 0;
        try (var all = output(out, "roles.tsv", COLUMNS); var retained = output(out, "retained.tsv", COLUMNS)) {
            for (String symbol : symbols) {
                String source = !q.containsKey(symbol) ? "RATIOS_ONLY" : !estimates.containsKey(symbol)
                        ? "COMBINED_ONLY" : separate ? "BOTH" : "INLINE";
                Ratios r = estimates.getOrDefault(symbol, new Ratios("NA", "NA", "NA", "NA"));
                double mis = nonnegative(r.mis, "wmis_cv"), non = nonnegative(r.non, "wnon_cv");
                double nMis = count(r.nMis, "n_mis"), nNon = count(r.nNon, "n_non");
                String role = "UNAVAILABLE", tier = "NA", distance = "NA", conflict = "NA";
                if (Double.isFinite(mis) && Double.isFinite(non)) {
                    double d = (mis - non) / Math.sqrt(2);
                    distance = Double.toString(d);
                    role = d > .1 ? "ONCOGENE" : d < .1 ? "TUMOUR_SUPPRESSOR" : "UNSPECIFIED";
                    if (d == .1) ties++;
                    conflict = Boolean.toString(d >= 0 && d < .1);
                    if (d >= 0 && d < .1) conflicts++;
                    if (Double.isFinite(nMis) && Double.isFinite(nNon))
                        tier = IntogenNativeTiers.role(mis, non, nMis, nNon);
                    else noTier++;
                } else missing++;
                String raw = q.getOrDefault(symbol, "NA");
                double value = qValue(raw, "QVALUE_stouffer_w");
                String status = !Double.isFinite(value) ? "MISSING" : value < .1 ? "PASS" : "FAIL";
                Review review = reviews.get(symbol);
                boolean resolved = role.equals("ONCOGENE") || role.equals("TUMOUR_SUPPRESSOR");
                if (review != null && review.decision.equals("KEEP") && !resolved)
                    throw new IOException("Cannot KEEP " + symbol + " with " + role + " role");
                String disposition = switch (status) {
                    case "MISSING" -> "NO_Q";
                    case "FAIL" -> "NOT_SIGNIFICANT";
                    default -> review != null ? review.decision : resolved ? "PENDING_REVIEW" : "NO_ROLE";
                };
                dispositions.merge(disposition, 1, Integer::sum);
                Object[] row = {symbol, source, r.mis, r.non, r.nMis, r.nNon, distance, role, conflict, tier,
                        raw, status, review == null ? "" : review.decision, review == null ? "" : review.reason, disposition};
                all.printRecord(row);
                if (disposition.equals("KEEP")) retained.printRecord(row);
            }
        }
        List<String> warnings = new ArrayList<>();
        if (conflicts > 0) warnings.add(conflicts + " distances in [0, 0.1) meet the literal suppressor rule "
                + "without an excess of nonsense over missense. Review direction_conflict before use.");
        if (ties > 0) warnings.add(ties + " distances equal 0.1. P042 leaves the role unspecified.");
        if (missing > 0) warnings.add(missing + " unavailable roles. Check unmatched symbols and nonfinite ratios.");
        if (noTier > 0) warnings.add(noTier + " rows lack usable counts. Supply n_mis and n_non for the tier comparison.");
        if (dispositions.containsKey("NO_Q")) warnings.add(dispositions.get("NO_Q") + " rows lack a finite combined q. "
                + "Significance skipped. Supply the final QVALUE_stouffer_w column.");
        if (dispositions.containsKey("PENDING_REVIEW")) warnings.add(dispositions.get("PENDING_REVIEW")
                + " candidates await manual review. Supply a decision and reason before retention.");
        if (!dispositions.containsKey("KEEP")) warnings.add("No explicit reviewed keeps. retained.tsv contains a header only.");
        return Map.of("symbols", symbols.size(), "combined_rows", q.size(), "ratio_rows", estimates.size(),
                "dispositions", dispositions, "direction_conflicts", conflicts, "unspecified", ties,
                "unavailable", missing, "warnings", warnings);
    }
}
