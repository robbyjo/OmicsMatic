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
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

/** Synthetic placeholders exercise score arithmetic, crop order and summary lookup. */
class NanoFiltCliTest {
    @TempDir Path root;
    private static final String HEADER = "row\tread_id\tlength\tquality_source\tmean_qscore\tpass_length"
            + "\tpass_quality\tpass_gc\tkept\toutput_length";
    private static final String SCORES = "read_id\tmean_qscore_template\tmean_qscore_2d\n";
    private static final String GOOD = "@a\nNNNN\n+\nIIII\n";

    private static String record(String name, String quality) {
        return "@" + name + "\n" + "N".repeat(quality.length()) + "\n+\n" + quality + "\n";
    }

    private Path input(String contents) throws IOException {
        return Files.writeString(root.resolve("input file.fastq"), contents);
    }

    private String summary(String rows) throws IOException {
        return Files.writeString(root.resolve("scores.txt"), SCORES + rows).toString();
    }

    private Path run(int expected, Path input, String... flags) throws IOException {
        Path dir = root.resolve("output folder");
        var args = new ArrayList<>(List.of("filter", "--input", input.toString(), "--out", dir.toString()));
        args.addAll(List.of(flags));
        byte[] before = Files.exists(input) ? Files.readAllBytes(input) : null;
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, NanoFiltCli.run(args.toArray(String[]::new), stream, stream),
                    () -> log.toString(StandardCharsets.UTF_8));
        }
        if (before != null) assertArrayEquals(before, Files.readAllBytes(input));
        String status = Files.readString(dir.resolve("analysis-status.json")).replaceAll("\\s+", "");
        String warnings = Files.readString(dir.resolve("WARNINGS.md"));
        assertTrue(status.contains("\"exit_code\":" + expected), status);
        assertTrue(Files.isRegularFile(dir.resolve("manifest.yaml")));
        if (expected == 0) {
            assertTrue(Files.isRegularFile(dir.resolve("summary.tsv")));
            List<String> lines = Files.readAllLines(dir.resolve("decisions.tsv"));
            assertEquals(HEADER, lines.get(0));
            int kept = 0;
            for (int row = 1; row < lines.size(); row++) {
                String[] f = lines.get(row).split("\t", -1);
                assertEquals(10, f.length);
                assertEquals(Integer.toString(row), f[0]);
                assertEquals(Boolean.toString(Boolean.parseBoolean(f[5]) && Boolean.parseBoolean(f[6])
                        && Boolean.parseBoolean(f[7])), f[8]);
                if (f[8].equals("true")) kept++;
                else assertEquals("0", f[9]);
            }
            assertEquals(kept * 4, Files.readAllLines(dir.resolve("filtered.fastq")).size());
            assertTrue(status.contains("\"output_records\":" + kept), status);
            assertTrue(status.contains("\"status\":\"" + (kept == 0 ? "NO_RESULT" : "completed") + "\""), status);
            if (kept == 0) assertTrue(warnings.contains("NO_RESULT"));
        } else {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(status.contains("\"status\":\"" + (expected == 3 ? "skipped" : "failed") + "\""), status);
            assertTrue(warnings.contains(marker), warnings);
            assertTrue(log.toString(StandardCharsets.UTF_8).contains(marker));
            for (String name : List.of("filtered.fastq", "summary.tsv", "decisions.tsv"))
                assertFalse(Files.exists(dir.resolve(name)), name);
        }
        return dir;
    }

    private static String[] decision(Path out, int row) throws IOException {
        return Files.readAllLines(out.resolve("decisions.tsv")).get(row).split("\t", -1);
    }

    private static String filtered(Path out) throws IOException {
        return Files.readString(out.resolve("filtered.fastq"));
    }

    @Test void commandIsRoutedAndExplainsTheFilters() {
        var text = new ByteArrayOutputStream();
        try (var stream = new PrintStream(text, true, StandardCharsets.UTF_8)) {
            assertEquals(0, JLinAlgCli.run(new String[]{"nanofilt", "--help"}, stream, stream));
        }
        String help = text.toString(StandardCharsets.UTF_8);
        for (String flag : List.of("filter", "--input", "--out", "--length", "--maxlength", "--quality"))
            assertTrue(help.contains(flag), help);
    }

    @Test void p217LengthBoundsAreInclusiveAndQualityIsAnIndependentCondition() throws IOException {
        String low = record("low", "I".repeat(800));
        String high = record("high", "I".repeat(1800));
        Path out = run(0, input(record("short", "I".repeat(799)) + low + record("poor", "!".repeat(900))
                + high + record("over", "I".repeat(1801))), "--length", "800", "--maxlength", "1800", "--quality", "10");
        assertEquals(low + high, filtered(out));
        assertEquals("false", decision(out, 1)[5]);
        assertEquals("false", decision(out, 3)[6]);
        assertEquals("false", decision(out, 5)[5]);
    }

    @Test void mixedScoresUseTheMeanErrorProbabilityInsteadOfTheMeanPhred() throws IOException {
        Path out = run(0, input(record("mixed", "!I") + record("uniform", "55")), "--quality", "10");
        String[] first = decision(out, 1);
        assertEquals("fastq", first[3]);
        assertEquals(-10 * Math.log10(0.50005), Double.parseDouble(first[4]), 1e-6);
        assertEquals("false", first[6]);
        assertEquals(record("uniform", "55"), filtered(out));
    }

    @Test void repeatedIdsRemainSeparateAndFullHeadersAreRetainedInGzipInput() throws IOException {
        String first = record("x/1 first", "5I"), second = record("x/1 second", "II"), third = record("x/2", "!I");
        Path gz = root.resolve("in.fastq.gz");
        try (var file = new GZIPOutputStream(Files.newOutputStream(gz))) {
            file.write((first.replace("\n+\n", "\n+x/1 first\n") + second + third).getBytes(StandardCharsets.UTF_8));
        }
        Path out = run(0, gz, "--maxlength", "1000000000000");
        assertEquals(first + second + third, filtered(out));
        assertEquals("x/1", decision(out, 1)[1]);
        assertEquals("x/1", decision(out, 2)[1]);
        assertEquals("x/2", decision(out, 3)[1]);
    }

    @Test void fastqMinimumLengthIsPostCropAndMaximumIsPreCrop() throws IOException {
        Path out = run(0, input(record("short", "IIII") + record("edge", "I5+?I") + record("long", "IIIIIII")),
                "--headcrop", "2", "--tailcrop", "1", "--length", "2", "--maxlength", "6");
        assertEquals(record("edge", "+?"), filtered(out));
        assertEquals("false", decision(out, 1)[5]);
        assertEquals("5", decision(out, 2)[2]);
        assertEquals("2", decision(out, 2)[9]);
        assertEquals("false", decision(out, 3)[5]);
    }

    @Test void gcBoundsOnTheOriginalRecordAreInclusive() throws IOException {
        String reads = "@low\nGAAA\n+\nIIII\n@high\nGCGA\n+\nIIII\n@under\nAAAA\n+\nIIII\n@over\nGGGG\n+\nIIII\n";
        Path out = run(0, input(reads), "--minGC", "0.25", "--maxGC", "0.75", "--headcrop", "2");
        assertEquals("@low\nAA\n+\nII\n@high\nGA\n+\nII\n", filtered(out));
        assertEquals("false", decision(out, 3)[7]);
        assertEquals("false", decision(out, 4)[7]);
    }

    @Test void noSurvivorsIsAValidEmptyResult() throws IOException {
        Path out = run(0, input(GOOD), "--length", "5");
        assertEquals("", filtered(out));
        assertEquals("false", decision(out, 1)[8]);
    }

    @ParameterizedTest
    @ValueSource(strings = {"1D", "2D", "1D2"})
    void summaryColumnDependsOnReadTypeAndIncludesTheQualityBoundary(String type) throws IOException {
        String a = record("a extra", "!!!!"), b = record("b", "IIII");
        Path out = run(0, input(a + b), "--summary", summary("b\t9.99\t10\na\t10\t9.99\n"),
                "--readtype", type, "--quality", "10");
        assertEquals(type.equals("1D") ? a : b, filtered(out));
        String[] atCutoff = decision(out, type.equals("1D") ? 1 : 2);
        assertEquals("summary", atCutoff[3]);
        assertEquals(10.0, Double.parseDouble(atCutoff[4]));
        assertEquals("true", atCutoff[6]);
    }

    @Test void summaryUsesOriginalLengthAndIgnoresGcEvenWhenCropped() throws IOException {
        Path out = run(0, input("@a\nAAAA\n+\n5?II\n@b\nAAAAA\n+\nIIIII\n"),
                "--summary", summary("a\t20\t20\nb\t20\t20\n"), "--length", "4", "--maxlength", "4",
                "--minGC", "0.5", "--headcrop", "1", "--tailcrop", "1", "--quality", "10");
        assertEquals("@a\nAA\n+\n?I\n", filtered(out));
        String[] hit = decision(out, 1);
        assertEquals("4", hit[2]);
        assertEquals("true", hit[7]);
        assertEquals("2", hit[9]);
        assertEquals("false", decision(out, 2)[5]);
    }

    @Test void absentSummaryIdUsesComputedScoreWithWarning() throws IOException {
        String b = record("b", "IIII");
        Path out = run(0, input(GOOD + b + record("c", "!!!!")), "--summary", summary("a\t1\t2\n"), "--quality", "10");
        assertEquals(b, filtered(out));
        assertEquals("fallback", decision(out, 2)[3]);
        assertEquals("fallback", decision(out, 3)[3]);
        assertEquals(40, Double.parseDouble(decision(out, 2)[4]), 1e-6);
        String warning = Files.readString(out.resolve("WARNINGS.md")).toLowerCase(java.util.Locale.ROOT);
        assertTrue(warning.contains("fallback") || warning.contains("missing") || warning.contains("absent"), warning);
    }

    @Test void lastSummaryEntryWinsAndAppliesToEveryOccurrence() throws IOException {
        String x = record("x one", "!!!!") + record("x two", "!!!!");
        Path out = run(0, input(x), "--summary", summary("x\t1\t1\nx\t12\t1\n"), "--quality", "10");
        assertEquals(x, filtered(out));
        assertEquals(12, Double.parseDouble(decision(out, 2)[4]));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).toLowerCase(java.util.Locale.ROOT).contains("duplicate"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"@z\nNN\n+\n", "@z\nNN\n+\nI\n", "z\nN\n+\nI\n", "@z\nN\n-\nI\n",
            "@z\nN\n+other\nI\n", "@z\nN\n+\n \n", "@z\nZ\n+\nI\n"})
    void laterBadRecordDoesNotPublishEarlierHits(String invalid) throws IOException {
        run(2, input(GOOD + invalid));
    }

    @ParameterizedTest
    @ValueSource(strings = {"other\tmean_qscore_template\na\t12\n", "read_id\tother\na\t12\n",
            "read_id\tmean_qscore_template\na\t12\nb\tbad\n", "read_id\tmean_qscore_template\na\t12\nb\n"})
    void malformedSummaryFailsCleanly(String contents) throws IOException {
        Path scores = Files.writeString(root.resolve("bad summary.txt"), contents);
        run(2, input(GOOD), "--summary", scores.toString(), "--quality", "10");
    }

    @Test void missingFastqSkips() throws IOException {
        run(3, root.resolve("absent.fq"));
    }

    @Test void missingSummarySkips() throws IOException {
        run(3, input(GOOD), "--summary", root.resolve("absent.txt").toString());
    }

    @ParameterizedTest
    @CsvSource({"--length,0", "--maxlength,0", "--length,2.5", "--quality,-1", "--quality,2.5",
            "--headcrop,-1", "--tailcrop,-1", "--minGC,-0.1", "--maxGC,1.1", "--minGC,NaN", "--readtype,other"})
    void rejectsInvalidOptions(String option, String value) throws IOException {
        run(2, input(GOOD), option, value);
    }

    @Test void reversedBoundsFail() throws IOException {
        run(2, input(GOOD), "--length", "5", "--maxlength", "4");
    }

    @Test void calculatedQualityIsNotRoundedBeforeTheInclusiveCutoff() throws IOException {
        Path out = run(0, input(record("q", "+".repeat(800))), "--length", "800", "--maxlength", "1800", "--quality", "10");
        assertEquals("9.999999999999998", decision(out, 1)[4]);
        assertEquals("false", decision(out, 1)[6]);
        assertEquals("", filtered(out));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("rounding"));
    }
}
