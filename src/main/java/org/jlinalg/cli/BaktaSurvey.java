/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.Checkm2Runtime.require;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Numerical checks on the aggregate columns published for P054. */
final class BaktaSurvey {
    private BaktaSurvey() {}
    private static final List<String> COLUMNS = List.of("bin", "Completeness_CheckM2", "Contamination_CheckM2",
            "bakta_tRNA_all", "bakta_tRNA_uniq", "bakta_16S", "bakta_23S", "bakta_5S",
            "barrnap_16S", "barrnap_23S", "barrnap_5S", "uniq_trna_arc", "MAG_status", "gtdb_classification");
    private static final List<String> MARKERS = List.of("5S", "16S", "23S");

    private static String field(CSVRecord row, String column) throws IOException {
        String s = PhmTables.field(row, column);
        require(s.equals(s.strip()) && !s.equals("NA") && !s.equals(".")
                && s.chars().noneMatch(Character::isISOControl), "Invalid " + column + " at row " + row.getRecordNumber());
        return s;
    }

    private static int count(CSVRecord row, String column) throws IOException {
        String text = field(row, column);
        require(text.matches("[0-9]+"), "Invalid " + column + " count at row " + row.getRecordNumber());
        return Integer.parseInt(text);
    }

    private static BigDecimal score(CSVRecord row, String column) throws IOException {
        String text = field(row, column);
        require(text.matches("[0-9]+(?:\\.[0-9]+)?"), "Invalid " + column + " at row " + row.getRecordNumber());
        return new BigDecimal(text);
    }

    private static int presence(CSVRecord row, String prefix) throws IOException {
        int bits = 0;
        for (int k = 0; k < MARKERS.size(); k++)
            if (count(row, prefix + "_" + MARKERS.get(k)) > 0) bits |= 1 << k;
        return bits;
    }

    private static String missing(int bits) {
        var result = new StringJoiner(",");
        for (int k = 0; k < MARKERS.size(); k++) if ((bits & (1 << k)) == 0) result.add(MARKERS.get(k));
        return result.toString();
    }

    private static final class Totals {
        int rows, reportedHigh, namedHigh, unionHigh, namedDifferences, unionDifferences, overTwenty, split;
        void add(String reported, String named, String union, boolean noncanonical, boolean splitEvidence) {
            rows++;
            if (reported.equals("HQ")) reportedHigh++;
            if (named.equals("HQ")) namedHigh++;
            if (union.equals("HQ")) unionHigh++;
            if (!reported.equals(named)) namedDifferences++;
            if (!reported.equals(union)) unionDifferences++;
            if (noncanonical) overTwenty++;
            if (splitEvidence) split++;
        }
    }

    static void run(Path input, Path stage, List<String> warnings) throws IOException {
        var totals = new TreeMap<String,Totals>();
        var seen = new HashSet<String>();
        try (var rows = IntogenTables.open(input, COLUMNS);
             var out = output(stage, "screens.tsv", "bin", "domain", "reported", "completeness", "contamination",
                     "unique_count", "noncanonical_unique", "named_source", "missing_named", "missing_union",
                     "split_evidence", "named_screen", "union_screen", "named_match", "union_match")) {
            for (var row : rows) {
                String bin = field(row, "bin");
                require(seen.add(bin), "Duplicate bin " + bin);
                String label = field(row, "MAG_status");
                require(Set.of("HQ","MQ").contains(label), "Expected P054 HQ or MQ for " + bin);
                String domain = switch (field(row, "gtdb_classification").split(";", 2)[0]) {
                    case "d__Bacteria" -> "Bacteria";
                    case "d__Archaea" -> "Archaea";
                    default -> throw new IOException("Unknown domain for " + bin);
                };
                boolean bacterial = domain.equals("Bacteria");
                BigDecimal complete = score(row, "Completeness_CheckM2");
                BigDecimal contamination = score(row, "Contamination_CheckM2");
                require(complete.compareTo(BigDecimal.valueOf(100)) <= 0, "Completeness above 100 for " + bin);
                int b = count(row, "bakta_tRNA_uniq"), a = count(row, "uniq_trna_arc");
                require(b <= count(row, "bakta_tRNA_all"), "Bakta unique count exceeds total for " + bin);
                int unique = bacterial ? b : a;
                int bakta = presence(row, "bakta"), barrnap = presence(row, "barrnap");
                int named = bacterial ? bakta : barrnap, union = bakta | barrnap;
                boolean split = union == 7 && bakta != 7 && barrnap != 7;
                boolean high = complete.compareTo(BigDecimal.valueOf(90)) > 0
                        && contamination.compareTo(BigDecimal.valueOf(5)) < 0 && unique >= 18;
                String lower = complete.compareTo(BigDecimal.valueOf(50)) >= 0
                        && contamination.compareTo(BigDecimal.TEN) < 0 ? "MQ" : "BELOW";
                String first = high && named == 7 ? "HQ" : lower;
                String second = high && union == 7 ? "HQ" : lower;
                out.printRecord(bin, domain, label, complete, contamination, unique, unique > 20,
                        bacterial ? "bakta" : "barrnap", missing(named), missing(union), split,
                        first, second, label.equals(first), label.equals(second));
                totals.computeIfAbsent(domain, k -> new Totals()).add(label, first, second, unique > 20, split);
            }
        }
        require(!seen.isEmpty(), "Supply P054 summary rows");
        try (var out = output(stage, "summary.tsv", "domain", "rows", "reported_hq", "named_hq", "union_hq",
                "named_differences", "union_differences", "unique_over_20", "split_evidence")) {
            for (var e : totals.entrySet()) {
                Totals t = e.getValue();
                out.printRecord(e.getKey(), t.rows, t.reportedHigh, t.namedHigh, t.unionHigh,
                        t.namedDifferences, t.unionDifferences, t.overTwenty, t.split);
                if (t.namedDifferences > 0 || t.unionDifferences > 0)
                    warnings.add("WARNING. " + e.getKey() + " differences from supplied labels with named sources "
                            + t.namedDifferences + ", with combined sources " + t.unionDifferences + ". Review screens.tsv.");
                if (t.overTwenty > 0) warnings.add("WARNING. " + t.overTwenty + " " + e.getKey()
                        + " unique counts exceed 20. Check the definition before interpreting amino acid coverage.");
            }
        }
        warnings.add("WARNING. These are numerical screens using published counts as proxies. "
                + "Confirm amino acid coverage separately. Combining rRNA sources is a sensitivity analysis. "
                + "Retain the original MAG_status for reporting.");
    }
}
