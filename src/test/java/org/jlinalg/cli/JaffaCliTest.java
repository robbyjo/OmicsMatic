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
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class JaffaCliTest {
    @TempDir Path root;
    private static final String HEADER = "sample\ttranscript\tspanning_pairs\tspanning_reads\tchrom1\tbase1\t"
            + "strand1\tchrom2\tbase2\tstrand2\tgap\tinframe\taligns\trearrangement\tcontig_break\tfusion_genes\n";
    private static final String CSV = "sample,fusion genes,chrom1,base1,strand1,chrom2,base2,strand2,gap (kb),"
            + "spanning pairs,spanning reads,inframe,aligns,rearrangement,contig,contig break,classification,known";
    private static final String RESULT = "jaffa_results.csv";

    private static String row(String id, int base, String pairs, int reads, String gap,
                              boolean aligns, String rearrangement) {
        return String.join("\t", "S1", id, pairs, Integer.toString(reads), "chr1", Integer.toString(base),
                "+", "chr2", "500", "-", gap, "NA", aligns ? "TRUE" : "FALSE", rearrangement, "25", "A:B") + "\n";
    }

    private Path input(String rows) throws IOException {
        return Files.writeString(root.resolve("input.tsv"), HEADER + rows);
    }

    private static String invoke(String[] args, int code) {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(code, JaffaCli.run(args, stream, stream), () -> log.toString(StandardCharsets.UTF_8));
        }
        return log.toString(StandardCharsets.UTF_8);
    }

    private Path run(String mode, Path file, int code, String... flags) throws IOException {
        Path out = root.resolve(mode + " result");
        var args = new ArrayList<>(List.of(mode, "--input", file.toString(), "--out", out.toString()));
        args.addAll(List.of(flags));
        byte[] before = Files.exists(file) ? Files.readAllBytes(file) : null;
        String log = invoke(args.toArray(String[]::new), code);
        if (before != null) assertArrayEquals(before, Files.readAllBytes(file));
        String status = Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+", "");
        assertTrue(status.contains("\"exit_code\":" + code), status);
        assertTrue(Files.isRegularFile(out.resolve("manifest.yaml")));
        assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
        if (code != 0) {
            String marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.contains(marker), log);
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            assertFalse(Files.exists(out.resolve(RESULT)));
        } else {
            assertTrue(Files.isRegularFile(out.resolve("decisions.tsv")));
        }
        return out;
    }

    private static List<CSVRecord> results(Path out) throws IOException {
        try (var reader = Files.newBufferedReader(out.resolve(RESULT));
             var parser = CSVFormat.DEFAULT.builder().setHeader().setSkipHeaderRecord(true).get().parse(reader)) {
            assertEquals(List.of(CSV.split(",")), parser.getHeaderNames());
            List<CSVRecord> rows = parser.getRecords();
            rows.forEach(r -> assertTrue(r.isConsistent(), r::toString));
            return rows;
        }
    }

    private static List<String> column(List<CSVRecord> rows, String name) {
        return rows.stream().map(r -> r.get(name)).toList();
    }

    @Test void mainHelpDescribesBothModes() {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(0, JLinAlgCli.run(new String[]{"jaffa", "--help"}, stream, stream));
        }
        String help = log.toString(StandardCharsets.UTF_8);
        for (String word : List.of("report", "audit", "--input", "--out")) assertTrue(help.contains(word), help);
    }

    @Test void mergeSelectsRepresentativeBeforeSummingSupportWithinEachSample() throws IOException {
        String text = HEADER
                + row("other", 101, "6", 1, "Inf", false, "TRUE").replace("A:B", "C:D")
                + row("fewer", 101, "1", 3, "Inf", false, "TRUE")
                + row("first", 101, "2", 0, "Inf", true, "TRUE")
                + row("second", 101, "2", 4, "Inf", false, "TRUE")
                + row("separate", 101, "-", 2, "Inf", true, "TRUE").replace("S1\t", "S2\t")
                + row("extra", 101, "-", 1, "Inf", true, "TRUE").replace("S1\t", "S2\t")
                + row("mixed", 102, "-", 1, "Inf", true, "TRUE")
                + row("numeric", 102, "1", 0, "Inf", true, "TRUE");
        Path file = root.resolve("input.tsv.gz");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(file))) {
            gzip.write(text.getBytes(StandardCharsets.UTF_8));
        }
        Path known = Files.writeString(root.resolve("known.tsv"), "gene1\tgene2\nB\tA\n");
        List<CSVRecord> rows = results(run("report", file, 0, "--known", known.toString()));
        assertEquals(List.of("first", "numeric", "separate"), column(rows, "contig"));
        assertEquals(List.of("S1", "S1", "S2"), column(rows, "sample"));
        assertEquals(List.of("11", "1", "-"), column(rows, "spanning pairs"));
        assertEquals(List.of("8", "1", "3"), column(rows, "spanning reads"));
        assertEquals(List.of("HighConfidence", "HighConfidence", "MediumConfidence"), column(rows, "classification"));
        assertEquals(List.of("Yes", "Yes", "Yes"), column(rows, "known"));
        assertEquals("A:B", rows.get(0).get("fusion genes"));
        assertEquals("Inf", rows.get(0).get("gap (kb)"));
    }

    @Test void classThenTotalSupportThenGapThenStableOrder() throws IOException {
        Path file = input(row("regular", 101, "10", 30, "199", true, "FALSE")
                + row("low", 102, "9", 2, "205", false, "TRUE")
                + row("medium", 103, "8", 0, "205", true, "TRUE")
                + row("infinite", 104, "3", 1, "Inf", true, "TRUE")
                + row("tieB", 105, "1", 3, "200", true, "FALSE")
                + row("tieA", 106, "2", 2, "200", true, "TRUE")
                + row("more", 107, "1", 4, "400", true, "TRUE")
                + row("tooFew", 108, "7", 1, "201", false, "TRUE")
                + row("noPairs", 109, "0", 5, "201", false, "TRUE")
                + row("noReads", 110, "0", 0, "201", true, "TRUE"));
        List<CSVRecord> rows = results(run("report", file, 0, "--keep-regular", "yes"));
        assertEquals(List.of("more", "tieB", "tieA", "infinite", "medium", "low", "regular"), column(rows, "contig"));
        assertEquals(List.of("HighConfidence", "HighConfidence", "HighConfidence", "HighConfidence",
                "MediumConfidence", "LowConfidence", "PotentialRegularTranscript"), column(rows, "classification"));
        assertTrue(rows.stream().allMatch(r -> r.get("known").equals("-")));
    }

    @Test void noResultKeepsDecisionsAndHeader() throws IOException {
        Path file = input(row("regular", 101, "2", 3, "11", true, "FALSE")
                + row("short", 102, "2", 3, "10", true, "TRUE")
                + row("unknown", 103, "2", 3, "210", true, "NA")
                + row("unsupported", 104, "0", 0, "210", true, "TRUE"));
        Path out = run("report", file, 0);
        assertTrue(results(out).isEmpty());
        assertTrue(Files.readAllLines(out.resolve("decisions.tsv")).size() > 1);
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("NO_RESULT"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    private static String auditRow(int base, String pairs, String id, String classification) {
        return "S1,A:B,chr1," + base + ",+,chr2,500,-,Inf," + pairs + ",2,NA,TRUE,TRUE,\""
                + id + "\",25," + classification + ",-\n";
    }

    @Test void auditOfReportPreservesClassificationAndCounts() throws IOException {
        Path file = input(row("one", 101, "1", 1, "Inf", true, "TRUE")
                + row("two", 102, "-", 2, "Inf", true, "TRUE"));
        Path report = run("report", file, 0);
        Path audit = run("audit", report.resolve(RESULT), 0);
        var rows = results(audit);
        assertEquals(List.of("one", "two"), column(rows, "contig"));
        assertEquals(List.of("HighConfidence", "MediumConfidence"), column(rows, "classification"));
        assertEquals(List.of("1", "-"), column(rows, "spanning pairs"));
        assertEquals(List.of("1", "2"), column(rows, "spanning reads"));
    }

    @Test void auditWarnsOnMisclassification() throws IOException {
        Path file = Files.writeString(root.resolve("report.csv"), CSV + "\n"
                + auditRow(101, "1", "one", "LowConfidence"));
        Path out = run("audit", file, 0);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("WARNING"));
        assertEquals(List.of("HighConfidence"), column(results(out), "classification"));
    }

    @Test void auditWarnsOnWrongOrderEvenWhenClassesAgree() throws IOException {
        Path file = Files.writeString(root.resolve("report.csv"), CSV + "\n"
                + auditRow(101, "-", "one", "MediumConfidence")
                + auditRow(102, "1", "two", "HighConfidence"));
        Path out = run("audit", file, 0);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("WARNING"));
        assertEquals(List.of("two", "one"), column(results(out), "contig"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"report", "audit"})
    void missingInputSkips(String mode) throws IOException {
        run(mode, root.resolve("missing." + (mode.equals("report") ? "tsv" : "csv")), 3);
    }

    @ParameterizedTest
    @ValueSource(strings = {"-1", "1.5", "NaN", "two"})
    void malformedCountAfterValidRowFailsWithoutPartialReport(String pairs) throws IOException {
        run("report", input(row("valid", 101, "2", 1, "Inf", true, "TRUE")
                + row("invalid", 102, pairs, 1, "Inf", true, "TRUE")), 2);
    }

    @Test void invalidKnownColumnsFail() throws IOException {
        Path known = Files.writeString(root.resolve("wrong.tsv"), "gene1\tgene3\nA\tB\n");
        run("report", input(row("one", 101, "1", 2, "Inf", true, "TRUE")), 2, "--known", known.toString());
    }

    @Test void truncatedAuditRowFails() throws IOException {
        run("audit", Files.writeString(root.resolve("short.csv"), CSV + "\nS1,A:B,chr1\n"), 2);
    }

    @Test void originalKeyCollisionPreservesMembershipAndWarns() throws IOException {
        Path file = input(row("first", 123, "1", 2, "Inf", true, "TRUE")
                + row("second", 23, "2", 1, "Inf", true, "TRUE").replace("chr1", "chr11"));
        Path out = run("report", file, 0);
        assertEquals(List.of("second"), column(results(out), "contig"));
        assertEquals(List.of("3"), column(results(out), "spanning reads"));
        assertEquals(List.of("3"), column(results(out), "spanning pairs"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("key_collision"));
        assertEquals(List.of("input_row\trepresentative_row", "1\t2", "2\t2"),
                Files.readAllLines(out.resolve("members.tsv")));
    }

    @Test void unknownRepresentativeCannotFallBackToAnotherMember() throws IOException {
        Path file = input(row("top", 101, "2", 1, "Inf", true, "NA")
                + row("runnerUp", 101, "1", 1, "Inf", true, "TRUE"));
        Path out = run("report", file, 0);
        assertTrue(results(out).isEmpty());
        assertTrue(Files.readString(out.resolve("decisions.tsv")).contains("unknown_rearrangement"));
    }

    @Test void malformedKeepOptionFails() throws IOException {
        run("report", input(row("one", 101, "1", 2, "Inf", true, "TRUE")), 2, "--keep-regular", "true");
    }

    @Test void existingOutputIsNeverReplaced() throws IOException {
        Path out = Files.createDirectory(root.resolve("existing"));
        Path previous = Files.writeString(out.resolve(RESULT), "preserve");
        Path file = input(row("one", 101, "2", 3, "Inf", true, "TRUE"));
        invoke(new String[]{"report", "--input", file.toString(), "--out", out.toString()}, 2);
        assertEquals("preserve", Files.readString(previous));
        assertFalse(Files.exists(out.resolve("analysis-status.json")));
    }
}
