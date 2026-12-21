/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Sensitivity of the P111 q-value screen to the wording of its count filter. */
final class IntogenSelection {
    private IntogenSelection() {}
    private static final List<String> INPUT = List.of("group", "gene_name", "n_syn", "n_mis", "n_non",
            "n_spl", "n_ind", "qglobal_cv");
    private static final List<String> POLICIES = List.of("subs_ge8", "subs_gt8", "all_ge8", "all_gt8");

    private static long count(CSVRecord row, String column) throws IOException {
        double n = IntogenRoles.count(row.get(column), column);
        if (!Double.isFinite(n)) throw new IOException("Missing " + column + " at row " + row.getRecordNumber());
        return (long)n;
    }

    private static String flag(double q, long syn, long events, int minimum) {
        if (!Double.isFinite(q)) return "NA";
        return Boolean.toString(q < .01 && (syn > 0 || events >= minimum));
    }

    static Map<String,Object> run(Map<String,String> opts, Path out) throws IOException {
        var groups = new LinkedHashSet<String>();
        var genes = new LinkedHashMap<String, Map<String, List<String>>>();
        var columns = new ArrayList<>(INPUT);
        columns.addAll(POLICIES);
        int rows = 0, sensitive = 0, unavailable = 0;
        try (var data = IntogenTables.open(IntogenCli.file(opts, "dndscv"), INPUT);
             var table = output(out, "selection.tsv", columns.toArray(String[]::new))) {
            for (var row : data) {
                String group = IntogenRoles.label(row, "group"), gene = IntogenRoles.label(row, "gene_name");
                if (group.contains(",")) throw new IOException("Group names cannot contain commas");
                groups.add(group);
                double q = IntogenRoles.qValue(row.get("qglobal_cv"), "qglobal_cv");
                if (!Double.isFinite(q)) unavailable++;
                long syn = count(row, "n_syn");
                long subs = count(row, "n_mis") + count(row, "n_non") + count(row, "n_spl");
                long all = subs + count(row, "n_ind");
                var flags = List.of(flag(q, syn, subs, 8), flag(q, syn, subs, 9),
                        flag(q, syn, all, 8), flag(q, syn, all, 9));
                if (genes.computeIfAbsent(gene, k -> new HashMap<>()).put(group, flags) != null)
                    throw new IOException("Duplicate gene " + gene + " in group " + group);
                if (!flags.get(1).equals(flags.get(2))) sensitive++;
                var values = new ArrayList<String>();
                for (String column : INPUT) values.add(row.get(column));
                values.addAll(flags);
                table.printRecord(values.toArray());
                rows++;
            }
        }
        if (groups.size() < 2) throw new IOException("Supply at least two distinct groups");
        int incomplete = 0;
        try (var table = output(out, "patterns.tsv", "gene_name", "policy", "pattern", "passing_groups",
                "unknown_groups")) {
            for (var gene : genes.entrySet()) {
                for (int i = 0; i < POLICIES.size(); i++) {
                    var pass = new ArrayList<String>();
                    var unknown = new ArrayList<String>();
                    for (String group : groups) {
                        var flags = gene.getValue().get(group);
                        if (flags == null || flags.get(i).equals("NA")) unknown.add(group);
                        else if (flags.get(i).equals("true")) pass.add(group);
                    }
                    if (i == 0 && !unknown.isEmpty()) incomplete++;
                    String pattern = !unknown.isEmpty() ? "INCOMPLETE" : pass.isEmpty() ? "NONE"
                            : pass.size() == groups.size() ? "ALL" : pass.size() == 1 ? "ONE" : "SOME";
                    table.printRecord(gene.getKey(), POLICIES.get(i), pattern,
                            String.join(",", pass), String.join(",", unknown));
                }
            }
        }
        var warnings = new ArrayList<String>();
        warnings.add("Screen only. Check effect direction separately and verify the supplied groups before interpretation.");
        if (sensitive > 0) warnings.add(sensitive + " gene/group decisions depend on the count rule. "
                + "Compare all four columns before choosing how to handle eight events and indels.");
        if (incomplete > 0) warnings.add(incomplete + " genes are INCOMPLETE. Check unknown_groups for "
                + "absent rows or unavailable qglobal_cv values before interpreting group specificity.");
        return Map.of("groups", List.copyOf(groups), "genes", genes.size(), "rows", rows,
                "policy_sensitive_rows", sensitive, "unavailable_q", unavailable,
                "incomplete_genes", incomplete, "warnings", warnings);
    }
}
