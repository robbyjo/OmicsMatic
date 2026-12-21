/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class IntogenRolesTest {
    @TempDir Path temp;
    private static final String RATIOS = "gene_name\twmis_cv\twnon_cv\n";
    private static final String Q = "SYMBOL\tQVALUE_stouffer_w\n";
    private static final String INLINE = "SYMBOL\tQVALUE_stouffer_w\twmis_cv\twnon_cv\n";
    private static final String REVIEW = "SYMBOL\tdecision\treason\n";

    private String file(String name, String contents) throws IOException {
        Path path = temp.resolve(name);
        if (name.endsWith(".gz")) {
            try (var stream = new GZIPOutputStream(Files.newOutputStream(path))) {
                stream.write(contents.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(path, contents);
        return path.toString();
    }

    private Path run(int expected, String... inputs) throws IOException {
        return invoke("roles", expected, inputs);
    }

    private Path invoke(String op, int expected, String... inputs) throws IOException {
        Path out = Files.createTempDirectory(temp, "case-").resolve("analysis");
        var args = new ArrayList<>(List.of(op, "--out", out.toString()));
        args.addAll(List.of(inputs));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, IntogenCli.run(args.toArray(String[]::new), stream, stream), bytes::toString);
        }
        if (expected != 0) {
            assertTrue(bytes.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"), bytes::toString);
            assertFalse(Files.exists(out.resolve("selection.tsv")));
            assertFalse(Files.exists(out.resolve("patterns.tsv")));
            assertFalse(Files.exists(out.resolve("roles.tsv")));
            assertFalse(Files.exists(out.resolve("retained.tsv")));
        }
        return out;
    }

    private static List<CSVRecord> read(Path out, String table) throws IOException {
        try (var rows = IntogenTables.open(out.resolve(table), List.of("SYMBOL"))) {
            return rows.getRecords();
        }
    }

    private static List<String> column(List<CSVRecord> rows, String field) {
        return rows.stream().map(row -> row.get(field)).toList();
    }

    @Test void signedCutoffUsesStrictBinary64ComparisonsAndLeavesEqualityOpen() throws Exception {
        double at = .1 * Math.sqrt(2);
        assertEquals(.1, at / Math.sqrt(2));
        String data = RATIOS + "below\t" + Math.nextDown(at) + "\t0\n"
                + "equal\t" + at + "\t0\nabove\t" + Math.nextUp(at) + "\t0\n"
                + "zero\t1\t1\nnegative\t1\t2\n";
        var rows = read(run(0, "--dndscv", file("dnds.tsv", data)), "roles.tsv");
        assertEquals(List.of("TUMOUR_SUPPRESSOR", "UNSPECIFIED", "ONCOGENE",
                "TUMOUR_SUPPRESSOR", "TUMOUR_SUPPRESSOR"), column(rows, "paper_role"));
        assertEquals(List.of("true", "false", "false", "true", "false"), column(rows, "direction_conflict"));
        assertEquals(.1, Double.parseDouble(rows.get(1).get("distance")));
        for (var row : rows) {
            assertEquals("NA", row.get("intogen_role"));
            assertEquals("MISSING", row.get("q_status"));
            assertEquals("NO_Q", row.get("disposition"));
        }
    }

    @Test void tierAdjustmentsNeverAlterPaperDistanceOrUseGeneSpecificQ() throws Exception {
        String data = "gene_name\twmis_cv\twnon_cv\tn_mis\tn_non\tqglobal_cv\n"
                + "A\t3\t2\t0\t2\t0.001\nB\t1.05\t1\t2\t2\t0.002\n"
                + "C\t4\t1\t3\t1\t0.003\nD\t0.5\t0.1\t1\t2\t0.004\n";
        var rows = read(run(0, "--dndscv", file("ratios.tsv.gz", data)), "roles.tsv");
        assertEquals(List.of("LoF", "ambiguous", "Act", "ambiguous"), column(rows, "intogen_role"));
        assertEquals(List.of("ONCOGENE", "TUMOUR_SUPPRESSOR", "ONCOGENE", "ONCOGENE"),
                column(rows, "paper_role"));
        assertEquals(1 / Math.sqrt(2), Double.parseDouble(rows.get(0).get("distance")), 1e-15);
        assertTrue(rows.stream().allMatch(row -> row.get("q_status").equals("MISSING")));
    }

    @Test void separateInputsPreserveAllSymbolsAndRequireExplicitReviewForRetention() throws Exception {
        String d = file("d.tsv", RATIOS + "Z\t2\t1\nB\t1\t2\nA\t1\t3\nX\t5\t2\n");
        String q = file("q.tsv.gz", Q + "A\t0.09999999999999999\nC\t0.003\nB\t0.02\nX\t0\n");
        String review = file("review.tsv.gz", REVIEW + "B\tEXCLUDE\tflagged in audit\nA\tKEEP\tchecked manually\n");
        Path out = run(0, "--dndscv", d, "--combined", q, "--review", review);
        var rows = read(out, "roles.tsv");
        assertEquals(List.of("A", "C", "B", "X", "Z"), column(rows, "SYMBOL"));
        assertEquals(List.of("PASS", "PASS", "PASS", "PASS", "MISSING"), column(rows, "q_status"));
        assertEquals(List.of("KEEP", "NO_ROLE", "EXCLUDE", "PENDING_REVIEW", "NO_Q"), column(rows, "disposition"));
        assertEquals("UNAVAILABLE", rows.get(1).get("paper_role"));
        assertEquals(List.of("A"), column(read(out, "retained.tsv"), "SYMBOL"));
    }

    @Test void inlineCombinedTableUsesStrictFinalStoufferQAndNeverInfersManualDecisions() throws Exception {
        String table = "SYMBOL\tQVALUE_stouffer_w\tQVALUE_before_fml\twmis_cv\twnon_cv\tn_mis\tn_non\n"
                + "A\t0.1\t0.001\t1\t3\t2\t2\nB\t0.2\t0.001\t2\t1\t3\t1\n"
                + "C\t0.05\t0.8\t2\t1\t1\t1\nD\tNA\t0.001\t1\t2\t1\t1\n";
        Path out = run(0, "--combined", file("combined.tsv", table));
        var rows = read(out, "roles.tsv");
        assertEquals(List.of("FAIL", "FAIL", "PASS", "MISSING"), column(rows, "q_status"));
        assertEquals(List.of("NOT_SIGNIFICANT", "NOT_SIGNIFICANT", "PENDING_REVIEW", "NO_Q"),
                column(rows, "disposition"));
        assertEquals(List.of("LoF", "Act", "Act", "LoF"), column(rows, "intogen_role"));
        assertTrue(read(out, "retained.tsv").isEmpty());
    }

    @Test void unavailableRatiosAreKeptAndWarnedWithoutImputation() throws Exception {
        String table = INLINE + "A\t.01\tNA\t1\nB\t.02\t1\tNaN\nC\t.03\tInf\t0\n";
        Path out = run(0, "--combined", file("nonfinite.tsv", table));
        var rows = read(out, "roles.tsv");
        assertEquals(3, rows.size());
        for (var row : rows) {
            assertEquals("UNAVAILABLE", row.get("paper_role"));
            assertEquals("NO_ROLE", row.get("disposition"));
        }
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void invalidOrRepeatedEvidenceRejectsTheCompleteBatch() throws Exception {
        String original = file("ok.tsv", INLINE + "A\t.01\t2\t1\n");
        String d = file("d.tsv", RATIOS + "A\t2\t1\n");
        run(2, "--combined", original, "--dndscv", d);
        run(2, "--dndscv", file("dup.tsv", RATIOS + "A\t1\t2\nA\t1\t2\n"));
        for (String last : List.of("A\t.02\t1\t3", "B\t-.01\t3\t1", "B\t1.1\t1\t3",
                "B\t.04\t-1\t0", "B\t.04\t2\tbad", "B\t.04\t2")) {
            run(2, "--combined", file("bad.tsv", INLINE + "A\t.01\t2\t1\n" + last + "\n"));
        }
    }

    @Test void conflictingUnmatchedAndUnsupportedReviewsLeaveNoRetainedPrefix() throws Exception {
        String q = file("review-input.tsv", INLINE + "A\t.04\t3\t1\nB\t.1\t3\t1\nC\t.02\t1\tNA\n");
        for (String last : List.of("A\tEXCLUDE\ttwice", "B\tKEEP\tthreshold", "C\tKEEP\tmissing",
                "Z\tEXCLUDE\tabsent", "B\tEXCLUDE\tthreshold")) {
            String review = file("bad-review.tsv", REVIEW + "A\tKEEP\tverified\n" + last + "\n");
            run(2, "--combined", q, "--review", review);
        }
        run(2, "--combined", q, "--review", file("other.tsv", REVIEW + "A\tMAYBE\tuncertain\n"));
    }

    @Test void absentInputIsAnActionableSkip() throws Exception {
        Path out = run(3, "--dndscv", temp.resolve("missing.tsv").toString());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
    }

    private static final String GROUPED = "group\tgene_name\tn_syn\tn_mis\tn_non\tn_spl\tn_ind\tqglobal_cv\n";
    private static final String EIGHT = "G1\tA\t0\t7\t0\t1\t3\t.001\n";
    private static final String OTHER = "G2\tA\t1\t0\t0\t0\t0\t.009\n";

    private Path selection(int code, String data) throws IOException {
        return invoke("p111-selection", code, "--dndscv", file("grouped.tsv.gz", GROUPED + data));
    }

    @Test void selectionSeparatesBothEightEventRulesIndelsAndSynonymousExemption() throws Exception {
        var out = selection(0, EIGHT + OTHER + "G1\tB\t0\t0\t2\t0\t6\t0\nG2\tB\t3\t9\t0\t0\t5\t.01\n");
        try (var data = IntogenTables.open(out.resolve("selection.tsv"), List.of("gene_name"))) {
            var rows = data.getRecords();
            assertEquals(List.of("true","true","false","false"), column(rows, "subs_ge8"));
            assertEquals(List.of("false","true","false","false"), column(rows, "subs_gt8"));
            assertEquals(List.of("true","true","true","false"), column(rows, "all_ge8"));
            assertEquals(List.of("true","true","false","false"), column(rows, "all_gt8"));
        }
        try (var data = IntogenTables.open(out.resolve("patterns.tsv"), List.of("pattern"))) {
            var rows = data.getRecords();
            assertEquals(List.of("ALL","ONE","ALL","ALL","NONE","NONE","ONE","NONE"), column(rows, "pattern"));
            assertEquals("G2", rows.get(1).get("passing_groups"));
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("2 gene/group decisions"));
    }

    @Test void absentAndUnknownGroupsNeverImplySpecificity() throws Exception {
        var out = selection(0, EIGHT + "G2\tA\t0\t0\t0\t0\t0\tNA\nG3\tB\t1\t1\t1\t1\t1\t.001\n");
        try (var data = IntogenTables.open(out.resolve("patterns.tsv"), List.of("pattern"))) {
            var rows = data.getRecords();
            assertEquals(8, rows.size());
            assertTrue(rows.stream().allMatch(row -> row.get("pattern").equals("INCOMPLETE")));
            assertEquals("G2,G3", rows.get(0).get("unknown_groups"));
            assertEquals("G1,G2", rows.get(7).get("unknown_groups"));
            assertEquals("G3", rows.get(7).get("passing_groups"));
        }
    }

    @Test void selectionRejectsDuplicatesBadCountsAndSingleGroupWithoutPublishingAnyRows() throws Exception {
        selection(2, EIGHT);
        for (String last : List.of(EIGHT, "G3\tA\t0\t-1\t0\t0\t0\t0\n", "G3\tA\t0\t1.2\t0\t0\t0\t0\n",
                "G3\tA\t0\t1\t0\t0\tNA\t0\n", "G3\tA\t0\t1\t0\t0\t0\t1.2\n", "X,Y\tA\t0\t1\t0\t0\t0\t0\n")) {
            selection(2, EIGHT + OTHER + last);
        }
    }
}
