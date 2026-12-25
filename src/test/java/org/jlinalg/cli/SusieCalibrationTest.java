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
import java.util.Arrays;
import java.util.List;
import java.util.UUID;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/** Exercise the Figure S3 intake independently of the optional individual-level runtime. */
final class SusieCalibrationTest {
    @TempDir Path temp;

    private static final String HEADER = "type\tphenotype_id\n";
    private static final String ROSTER = HEADER + "eqtl\tg1\npcqtl\tpc1\neqtl\tg2\npcqtl\tpc2\n";
    private static final String SETS = "arm\ttype\tphenotype_id\tcs_id\n";
    private static final String COUNTS = "original_eqtl\toriginal_pcqtl\tshuffled_eqtl\tshuffled_pcqtl\n";
    private static final String ORIGINAL = "original\teqtl\tg1\t1\n";
    private static final String SHUFFLED = "shuffled\tpcqtl\tpc2\t1\n";

    private String table(String content) throws IOException {
        return Files.writeString(Files.createTempFile(temp, "table-", ".tsv"), content).toString();
    }

    private Path run(int code, String... options) throws IOException {
        Path out = temp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("calibrate"));
        args.addAll(Arrays.asList(options));
        args.addAll(List.of("--out", out.toString()));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(code, SusieWorkflowCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        if (code != 0) {
            String prefix = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(StandardCharsets.UTF_8).contains(prefix), log::toString);
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(prefix));
            try (var files = Files.walk(out)) {
                assertEquals(List.of(), files.filter(f -> f.getFileName().toString().endsWith(".tsv")).toList());
            }
        }
        return out;
    }

    private Path summarize(int code, String roster, String members, String method) throws IOException {
        return run(code, "--phenotypes", table(roster), "--sets", table(members), "--null-method", method);
    }

    private static List<String[]> summary(Path out, int groups) throws IOException {
        var lines = Files.readAllLines(out.resolve("summary.tsv"));
        assertEquals(groups + 1, lines.size());
        assertEquals("arm\ttype\tphenotypes\twith_signal\tnum_cs\tfrac_signal", lines.get(0));
        return lines.stream().skip(1).map(s -> s.split("\t", -1)).toList();
    }

    private static void check(String[] row, String arm, String type, int hits, int sets) {
        assertEquals(6, row.length);
        assertEquals(List.of(arm, type, "2", Integer.toString(hits), Integer.toString(sets)),
                Arrays.asList(row).subList(0, 5));
        assertEquals(hits / 2.0, Double.parseDouble(row[5]), 1e-15);
    }

    private static String[] fisher(Path out, String expectedCounts) throws IOException {
        var lines = Files.readAllLines(out.resolve("fisher.tsv"));
        assertEquals(2, lines.size());
        assertEquals(COUNTS.strip() + "\todds_ratio\tp_two_sided", lines.get(0));
        String[] row = lines.get(1).split("\t", -1);
        assertEquals(6, row.length);
        assertEquals(expectedCounts, String.join("\t", Arrays.copyOf(row, 4)));
        return row;
    }

    @Test void figureS3UsesCountsOfSetsInTheReportedOrientation() throws IOException {
        String reported = "1809\t1673\t20\t18";
        Path out = run(0, "--counts", table(COUNTS + reported + "\n"));
        String[] row = fisher(out, reported);
        assertEquals(1809.0 * 18 / (1673 * 20), Double.parseDouble(row[4]), 1e-14);
        assertEquals(1.0, Double.parseDouble(row[5]));
        assertFalse(Files.exists(out.resolve("summary.tsv")), "The four bars omit phenotype-level denominators");
    }

    @Test void twoSidedFisherHandlesSparseTiesAndDegenerateMargins() {
        assertEquals(1.0, SusieCalibrationSummary.fisher(1809, 1673, 20, 18));
        assertEquals(0.0027594561852200836, SusieCalibrationSummary.fisher(1, 9, 11, 3), 1e-16);
        assertEquals(0.0027594561852200836, SusieCalibrationSummary.fisher(9, 1, 3, 11), 1e-16);
        assertEquals(2.0 / 252, SusieCalibrationSummary.fisher(0, 5, 5, 0), 1e-16);
        assertEquals(1.0, SusieCalibrationSummary.fisher(0, 0, 4, 8));
        assertEquals(1.0, SusieCalibrationSummary.fisher(0, 0, 0, 0));
        assertThrows(IllegalArgumentException.class, () -> SusieCalibrationSummary.fisher(0, -1, 4, 8));
    }

    @Test void countsDistinctPhenotypeSetPairsAndKeepsZeroSignalPhenotypes() throws IOException {
        String members = SETS.strip() + "\tvariant_id\tpip\n"
                + "original\teqtl\tg1\t1\trs1\t0.6\n"
                + "original\teqtl\tg1\t1\trs2\t0.4\n"
                + "original\teqtl\tg1\t1\trs2\t0.4\n"
                + "original\teqtl\tg1\t2\trs3\t1\n"
                + "original\tpcqtl\tpc1\t1\trs1\t1\n"
                + "original\tpcqtl\tpc2\t1\trs1\t1\n"
                + "shuffled\teqtl\tg1\t1\trs1\t1\n"
                + "shuffled\tpcqtl\tpc1\t1\trs2\t1\n"
                + "shuffled\tpcqtl\tpc1\t2\trs3\t1\n";
        Path out = summarize(0, ROSTER, members, "shuffled-expression");
        var rows = summary(out, 4);
        check(rows.get(0), "original", "eqtl", 1, 2);
        check(rows.get(1), "original", "pcqtl", 2, 2);
        check(rows.get(2), "shuffled", "eqtl", 1, 1);
        check(rows.get(3), "shuffled", "pcqtl", 1, 2);
        assertEquals(2.0, Double.parseDouble(fisher(out, "2\t2\t1\t2")[4]));
    }

    @Test void emptyMembershipTableWithHeaderMeansNoCredibleSets() throws IOException {
        Path out = summarize(0, ROSTER, SETS, "genotype-rows");
        var rows = summary(out, 4);
        check(rows.get(0), "original", "eqtl", 0, 0);
        check(rows.get(1), "original", "pcqtl", 0, 0);
        check(rows.get(2), "shuffled", "eqtl", 0, 0);
        check(rows.get(3), "shuffled", "pcqtl", 0, 0);
        assertEquals(1.0, Double.parseDouble(fisher(out, "0\t0\t0\t0")[5]));
    }

    @Test void originalOnlyDoesNotConstructAShuffledComparison() throws IOException {
        Path out = summarize(0, ROSTER, SETS + ORIGINAL + ORIGINAL, "original-only");
        var rows = summary(out, 2);
        check(rows.get(0), "original", "eqtl", 1, 1);
        check(rows.get(1), "original", "pcqtl", 0, 0);
        assertFalse(Files.exists(out.resolve("fisher.tsv")));
        summarize(2, ROSTER, SETS + ORIGINAL + SHUFFLED, "original-only");
    }

    @Test void missingOrUnrecognizedNullMethodIsNotInferred() throws IOException {
        run(2, "--phenotypes", table(ROSTER), "--sets", table(SETS + ORIGINAL + SHUFFLED));
        summarize(2, ROSTER, SETS + ORIGINAL + SHUFFLED, "unknown");
    }

    @Test void rejectsEmptyDuplicateOrUnbalancedRosters() throws IOException {
        for (String roster : List.of(HEADER, HEADER + "eqtl\tg1\n", ROSTER + "eqtl\tg1\npcqtl\tpc3\n",
                ROSTER + "eqtl\tg3\n", ROSTER.replace("g1", "NA")))
            summarize(2, roster, SETS, "genotype-rows");
    }

    @Test void lateInvalidMembershipCannotPublishEarlierCounts() throws IOException {
        for (String bad : List.of("original\teqtl\tmissing\t3", "original\teqtl\tpc1\t2",
                "other\teqtl\tg1\t1", "shuffled\tgene\tg1\t1", "original\teqtl\tg1",
                "original\teqtl\tg1\t", "original\teqtl\tg1\tNA", "original\teqtl\tg1\tNaN",
                "original\teqtl\tg1\t.", "original\teqtl\tg1\t1\textra"))
            summarize(2, ROSTER, SETS + ORIGINAL + SHUFFLED + bad + "\n", "shuffled-expression");
    }

    @Test void rejectsMalformedHeadersAndAbsentHeader() throws IOException {
        summarize(2, ROSTER, "type\tarm\tphenotype_id\tcs_id\neqtl\toriginal\tg1\t1\n", "genotype-rows");
        summarize(2, ROSTER, "", "genotype-rows");
        summarize(2, ROSTER, ORIGINAL, "genotype-rows");
    }

    @Test void countsRequireASingleNonnegativeIntegerTable() throws IOException {
        for (String body : List.of("", "-1\t3\t4\t5\n", "1.5\t2\t3\t4\n", "1\t2\t3\n",
                "1\t2\t3\t4\n1\t2\t3\t4\n", "1\t2\tNA\t4\n"))
            run(2, "--counts", table(COUNTS + body));
    }

    @Test void missingFilesSkipWithoutLeavingResults() throws IOException {
        String absent = temp.resolve("absent.tsv").toString();
        run(3, "--counts", absent);
        run(3, "--phenotypes", table(ROSTER), "--sets", absent, "--null-method", "genotype-rows");
        run(3, "--phenotypes", absent, "--sets", table(SETS), "--null-method", "shuffled-expression");
    }
}
