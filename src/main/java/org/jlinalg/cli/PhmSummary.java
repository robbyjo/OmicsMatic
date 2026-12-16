/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import jdistlib.Normal;
import org.apache.commons.csv.CSVRecord;
import org.jlinalg.genetics.ScdrsScores;

/** Cell-type forest table and explicitly grouped multiplicity correction. */
final class PhmSummary {
    static final Set<String> OPTIONS = Set.of("input", "out", "by", "p-source", "fdr");
    static final String HELP = """
            phm summarize --input TABLE.tsv[.gz] --out NEW [--by trait,tissue|none]
              [--p-source wald|reported] [--fdr 0.1]
            Required columns are cell_type and log_or. Wald uses positive std_error for
            two-sided P and log-odds intervals (estimate +/- 1.96 SE). Reported uses
            p_value for adjustment and can accept tables lacking standard errors.
            Default BH families are defined by trait when present, otherwise all rows.
            Use --by for named grouping columns. The source row order is preserved.
            summary.tsv includes both P sources, FDR and strict significance indicators.
            """;

    private PhmSummary() {}

    private static final List<String> STATISTICS = List.of("cell_type", "log_or", "std_error",
            "lower_95", "upper_95", "reported_p", "wald_p", "p_source", "p_value", "fdr",
            "significant", "positive_significant");

    private record Item(List<String> identity, String cell, double beta, double se, double reported,
                        double wald, double selected) {}

    private static List<String> families(String specification, List<String> header) throws IOException {
        if (specification == null) return header.contains("trait") ? List.of("trait") : List.of();
        if (specification.equals("none")) return List.of();
        List<String> names = Arrays.stream(specification.split(",", -1)).map(String::strip).toList();
        if (!header.containsAll(names) || names.contains("") || new HashSet<>(names).size() != names.size()
                || names.contains("input_row") || !Collections.disjoint(names, STATISTICS)) {
            throw new IOException("--by requires distinct metadata column names, or none");
        }
        return names;
    }

    private static double optional(CSVRecord r, String key) throws IOException {
        if (!r.isMapped(key)) return Double.NaN;
        String text = r.get(key);
        if (text.isBlank() || text.equals("NA") || text.equals(".")) return Double.NaN;
        return PhmTables.number(text, key);
    }

    private static Object shown(double value) {
        return Double.isNaN(value) ? "NA" : value;
    }

    static void run(Map<String,String> options, Path out, Map<String,Object> manifest,
                    List<String> warnings) throws Exception {
        var input = PhmTables.input(options, "input");
        String source = options.getOrDefault("p-source", "wald");
        if (!Set.of("wald", "reported").contains(source)) throw new IOException("Use --p-source wald or reported");
        double cutoff = FollowupSupport.number(options, "fdr", .1);
        if (cutoff < 0 || cutoff > 1) throw new IOException("FDR cutoff must be in [0,1]");

        List<Item> rows = new ArrayList<>();
        Map<List<String>,List<Integer>> groups = new LinkedHashMap<>();
        Set<List<String>> seen = new HashSet<>();
        List<String> grouping;
        List<String> ids = new ArrayList<>();
        try (var table = PhmTables.open(input.path(), "cell_type", "log_or")) {
            grouping = families(options.get("by"), table.getHeaderNames());
            if (table.getHeaderNames().contains("trait") && !grouping.contains("trait")) ids.add("trait");
            ids.addAll(grouping);
            for (CSVRecord record : table) {
                String cell = PhmTables.field(record, "cell_type");
                List<String> identity = new ArrayList<>();
                for (String name : ids) identity.add(PhmTables.field(record, name));
                var key = new ArrayList<>(identity);
                key.add(cell);
                if (!seen.add(key)) throw new IOException("Repeated trait/group/cell-type combination " + key);
                double beta = PhmTables.number(record, "log_or");
                double se = optional(record, "std_error"), reported = optional(record, "p_value");
                if (se <= 0 || (source.equals("wald") && Double.isNaN(se))) {
                    throw new IOException("Supply a positive std_error for a Wald calculation at row " + record.getRecordNumber());
                }
                if (reported < 0 || reported > 1 || (source.equals("reported") && Double.isNaN(reported))) {
                    throw new IOException("Supply p_value in [0,1] for a reported P at row " + record.getRecordNumber());
                }
                double wald = Double.isNaN(se) ? Double.NaN : 2 * Normal.cumulative(Math.abs(beta / se), 0, 1, false, false);
                List<String> family = identity.subList(identity.size() - grouping.size(), identity.size());
                groups.computeIfAbsent(List.copyOf(family), unused -> new ArrayList<>()).add(rows.size());
                rows.add(new Item(identity, cell, beta, se, reported, wald, source.equals("wald") ? wald : reported));
            }
        }
        if (rows.isEmpty()) throw new IOException("No cell-type effects in the input table");
        double[] q = new double[rows.size()];
        for (List<Integer> positions : groups.values()) {
            double[] p = positions.stream().mapToDouble(i -> rows.get(i).selected()).toArray();
            double[] adjusted = ScdrsScores.benjaminiHochberg(p);
            for (int i = 0; i < adjusted.length; i++) q[positions.get(i)] = adjusted[i];
        }
        List<String> header = new ArrayList<>(List.of("input_row"));
        header.addAll(ids);
        header.addAll(STATISTICS);
        try (var table = VariantScoreAnalysis.output(out, "summary.tsv", header.toArray(String[]::new))) {
            for (int i = 0; i < rows.size(); i++) {
                Item row = rows.get(i);
                List<Object> values = new ArrayList<>(List.of(i + 1));
                values.addAll(row.identity());
                values.addAll(List.of(row.cell(), row.beta(), shown(row.se()), shown(row.beta() - 1.96 * row.se()),
                        shown(row.beta() + 1.96 * row.se()), shown(row.reported()), shown(row.wald()), source,
                        row.selected(), q[i], q[i] < cutoff, q[i] < cutoff && row.beta() > 0));
                table.printRecord(values.toArray());
            }
        }
        input.check();
        manifest.put("input_sha256", FollowupSupport.hash(input.path()));
        manifest.put("p_source", source);
        manifest.put("family_columns", grouping);
        manifest.put("families", groups.size());
        manifest.put("cell_type_effects", rows.size());
        manifest.put("strict_fdr_cutoff", cutoff);
    }
}
