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

/** Hand-computed examples for already aligned synthetic character matrices. */
class AlistatCliTest {
    @TempDir Path root;

    private static final String SUMMARY = "family\tstatus\tsequences\ttotal_residues\tsmallest\tlargest"
            + "\taverage_length\talignment_length\tpair_count\taverage_identity_pct"
            + "\tmost_related_pair_pct\tmost_unrelated_pair_pct\tmost_distant_seq_pct";
    private static final String MEMBERS = "family\tindex\tid\tlength\tbest_pct\tbest_id\tworst_pct\tworst_id\tmost_distant";
    private static final String PAIRS = "family\ti\tj\tid_i\tid_j\tidentical\tdenominator\tidentity";
    private static final String TWO = ">first description\nAAAA\n>last\nAABB\n";

    private Path input(String data) throws IOException {
        return Files.writeString(root.resolve("aligned rows.fa"), data);
    }

    private Path manifest(String data) throws IOException {
        return Files.writeString(root.resolve("families.tsv"), data);
    }

    private static void gzip(Path path, String data) throws IOException {
        try (var stream = new GZIPOutputStream(Files.newOutputStream(path))) {
            stream.write(data.getBytes(StandardCharsets.UTF_8));
        }
    }

    private static List<String> rows(Path dir, String table) throws IOException {
        return Files.readAllLines(dir.resolve(table + ".tsv")).stream().skip(1).toList();
    }

    private static void checkTable(Path dir, String file, String header) throws IOException {
        List<String> lines = Files.readAllLines(dir.resolve(file));
        assertEquals(header, lines.get(0));
        int width = header.split("\t", -1).length;
        for (String row : lines) assertEquals(width, row.split("\t", -1).length, row);
    }

    private Path run(int expected, String mode, Path file, String... flags) throws IOException {
        Path out = root.resolve("result folder");
        var args = new ArrayList<>(List.of("summarize", mode, file.toString(), "--out", out.toString()));
        args.addAll(List.of(flags));
        byte[] before = Files.exists(file) ? Files.readAllBytes(file) : null;
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, AlistatCli.run(args.toArray(String[]::new), stream, stream),
                    () -> log.toString(StandardCharsets.UTF_8));
        }
        if (before != null) assertArrayEquals(before, Files.readAllBytes(file));
        String status = Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+", "");
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(status.contains("\"exit_code\":" + expected), status);
        assertTrue(Files.isRegularFile(out.resolve("manifest.yaml")));
        if (expected == 0) {
            checkTable(out, "summary.tsv", SUMMARY);
            checkTable(out, "members.tsv", MEMBERS);
            if (args.contains("yes")) checkTable(out, "pairs.tsv", PAIRS);
            else assertFalse(Files.exists(out.resolve("pairs.tsv")));
        } else {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(warnings.contains(marker), warnings);
            assertTrue(log.toString(StandardCharsets.UTF_8).contains(marker));
            for (String table : List.of("summary.tsv","members.tsv","pairs.tsv"))
                assertFalse(Files.exists(out.resolve(table)), table);
        }
        return out;
    }

    @Test void helpRoutesToSummaryAndNamesBothInputModes() {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(0, JLinAlgCli.run(new String[]{"alistat","--help"}, stream, stream));
        }
        String help = log.toString(StandardCharsets.UTF_8);
        for (String token : List.of("summarize","--input","--manifest","--pairs","--out"))
            assertTrue(help.contains(token), help);
    }

    @Test void mostDistantMeansLowestMaximumAndPairsUseTheLaterRowAsOuterIndex() throws IOException {
        Path dir = run(0, "--input", input(">a first\naa\nAA\n>b\nAaAB\n>c\nAABB\n>d last\nbbbb\n"),
                "--pairs", "yes");
        assertEquals(List.of("input\tcompleted\t4\t16\t4\t4\t4.0\t4\t6\t46\t75\t0\t50"), rows(dir,"summary"));
        assertEquals(List.of("input\t1\ta\t4\t75.0\tb\t0.0\td\tfalse",
                             "input\t2\tb\t4\t75.0\ta\t25.0\td\tfalse",
                             "input\t3\tc\t4\t75.0\tb\t50.0\ta\tfalse",
                             "input\t4\td\t4\t50.0\tc\t0.0\ta\ttrue"), rows(dir, "members"));
        assertEquals(List.of("input\t1\t2\ta\tb\t3\t4\t0.750",
                             "input\t1\t3\ta\tc\t2\t4\t0.500",
                             "input\t2\t3\tb\tc\t3\t4\t0.750",
                             "input\t1\t4\ta\td\t0\t4\t0.000",
                             "input\t2\t4\tb\td\t1\t4\t0.250",
                             "input\t3\t4\tc\td\t2\t4\t0.500"), rows(dir, "pairs"));
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("completed"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"-", ".", "_", "~"})
    void gapsDoNotMatchAndDenominatorUsesTheShorterUngappedLength(String g) throws IOException {
        Path dir = run(0, "--input", input(">short\nA"+g+g+"B\n>long\nA"+g+"CC\n"), "--pairs", "yes");
        assertEquals(List.of("input\tcompleted\t2\t5\t2\t3\t2.5\t4\t1\t50\t50\t50\t50"), rows(dir,"summary"));
        assertEquals(List.of("input\t1\t2\tshort\tlong\t1\t2\t0.500"), rows(dir,"pairs"));
    }

    @Test void unequalDenominatorsHaveEqualPairWeightsAndIdentitiesUseThreeDecimalPlaces() throws IOException {
        // 1/3, 2/3 and 2/6 give a mean of 4/9, while pooling would give 5/12.
        Path dir = run(0, "--input", input(">x\nAAA---\n>y\nABBCCC\n>z\nAABDDD\n"), "--pairs", "yes");
        assertEquals(List.of("input\t1\t2\tx\ty\t1\t3\t0.333",
                             "input\t1\t3\tx\tz\t2\t3\t0.667",
                             "input\t2\t3\ty\tz\t2\t6\t0.333"), rows(dir,"pairs"));
        assertEquals(List.of("input\tcompleted\t3\t15\t3\t6\t5.0\t6\t3\t44\t67\t33\t33"),rows(dir,"summary"));
    }

    @ParameterizedTest
    @CsvSource({"1,12", "3,38", "5,62", "7,88"})
    void exactHalfPercentTiesRoundToEven(int same, int percent) throws IOException {
        Path dir = run(0, "--input", input(">x\nAAAAAAAA\n>y\n"+"A".repeat(same)+"B".repeat(8-same)+"\n"));
        assertEquals(List.of("input\tcompleted\t2\t16\t8\t8\t8.0\t8\t1"+("\t"+percent).repeat(4)),rows(dir,"summary"));
    }

    @ParameterizedTest
    @CsvSource({"AAAA,AAAA,AAAA,100.0", "AAAA,BBBB,CCCC,0.0"})
    void tiesUseFirstOtherRowInInputOrderAndMarkEveryMostDistantRow(String x, String y, String z, String pct)
            throws IOException {
        Path dir = run(0, "--input", input(">z\n"+x+"\n>a\n"+y+"\n>f\n"+z+"\n"), "--pairs", "no");
        assertEquals(List.of("input\t1\tz\t4\t"+pct+"\ta\t"+pct+"\ta\ttrue",
                             "input\t2\ta\t4\t"+pct+"\tz\t"+pct+"\tz\ttrue",
                             "input\t3\tf\t4\t"+pct+"\tz\t"+pct+"\tz\ttrue"), rows(dir,"members"));
    }

    @Test void zeroDenominatorContributesZeroAndWarns() throws IOException {
        Path dir = run(0, "--input", input(">empty\n-._~\n>full\nABCD\n"), "--pairs", "yes");
        assertEquals(List.of("input\t1\t2\tempty\tfull\t0\t0\t0.000"), rows(dir, "pairs"));
        assertEquals(List.of("input\tcompleted\t2\t4\t0\t4\t2.0\t4\t1\t0\t0\t0\t0"), rows(dir, "summary"));
        assertTrue(Files.readAllLines(dir.resolve("WARNINGS.md")).stream()
                .anyMatch(s -> !s.isBlank() && !s.startsWith("#")));
    }

    @Test void singletonPreservesLengthsWithoutInventingSelfIdentity() throws IOException {
        Path dir = run(0, "--input", input(">only\nA-B\n"), "--pairs", "yes");
        assertEquals(List.of("input\tNO_RESULT\t1\t2\t2\t2\t2.0\t3\t0\tNA\tNA\tNA\tNA"),rows(dir,"summary"));
        assertTrue(rows(dir, "pairs").isEmpty());
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("NO_RESULT"));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    @Test void compressedInputAndRelativeManifestPathsKeepFamilyOrderAndSeparateNamespaces() throws IOException {
        Path data = Files.createDirectory(root.resolve("matrices"));
        gzip(data.resolve("one file.fa.gz"), TWO);
        Files.writeString(data.resolve("two.fa"), ">first\nAB\n>last\nAB\n");
        Path batch = manifest("family\tinput\nZ\tmatrices/one file.fa.gz\nB\tmatrices/two.fa\n");
        Path dir = run(0, "--manifest", batch, "--pairs", "yes");
        assertEquals(List.of("Z\tcompleted\t2\t8\t4\t4\t4.0\t4\t1\t50\t50\t50\t50",
                             "B\tcompleted\t2\t4\t2\t2\t2.0\t2\t1\t100\t100\t100\t100"),rows(dir,"summary"));
        assertEquals(List.of("Z\t1\t2\tfirst\tlast\t2\t4\t0.500",
                             "B\t1\t2\tfirst\tlast\t2\t2\t1.000"), rows(dir,"pairs"));
        assertEquals(4, rows(dir,"members").size());
    }

    @ParameterizedTest
    @ValueSource(strings = {"first\nAB\n", ">\nAB\n", ">x\nAB\n>x\nAB\n",
            ">x first\nAB\n>x next\nAB\n", ">x\nAAA\n>y\nAA\n", ">x\nAB\n>y\n"})
    void malformedMatricesLeaveNoTables(String invalid) throws IOException {
        run(2, "--input", input(invalid), "--pairs", "yes");
    }

    @ParameterizedTest
    @ValueSource(strings = {"family\tfile\nA\tone.fa\n", "family\tinput\n", "family\tinput\n\tone.fa\n",
            "family\tinput\nA\tone.fa\nA\ttwo.fa\n"})
    void malformedManifestsLeaveNoTables(String invalid) throws IOException {
        Files.writeString(root.resolve("one.fa"), TWO);
        Files.writeString(root.resolve("two.fa"), TWO);
        run(2,"--manifest",manifest(invalid),"--pairs","yes");
    }

    @Test void missingDirectInputSkips() throws IOException {
        run(3, "--input", root.resolve("unavailable.fa"));
    }

    @Test void missingManifestSkips() throws IOException {
        run(3, "--manifest", root.resolve("unavailable.tsv"));
    }

    @ParameterizedTest
    @ValueSource(booleans = {true, false})
    void lateFamilyFailureDiscardsAllEarlierTables(boolean absent) throws IOException {
        Files.writeString(root.resolve("one.fa"), TWO);
        if (!absent) Files.writeString(root.resolve("two.fa"), ">bad\nA\n>worse\nBB\n");
        Path batch = manifest("family\tinput\nA\tone.fa\nB\ttwo.fa\n");
        run(absent ? 3 : 2, "--manifest", batch, "--pairs", "yes");
    }

    @ParameterizedTest
    @ValueSource(strings = {"both", "neither", "bad-pairs", "duplicate"})
    void invalidOptionsNeverPublishResults(String issue) throws IOException {
        Path dir = root.resolve("invalid");
        String path = input(TWO).toString();
        var args = new ArrayList<>(List.of("summarize", "--out", dir.toString()));
        if (!issue.equals("neither")) args.addAll(List.of("--input", path));
        if (issue.equals("both")) args.addAll(List.of("--manifest", manifest("family\tinput\nA\taligned rows.fa\n").toString()));
        if (issue.equals("bad-pairs")) args.addAll(List.of("--pairs", "maybe"));
        if (issue.equals("duplicate")) args.addAll(List.of("--input", path));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(2, AlistatCli.run(args.toArray(String[]::new), stream, stream));
        }
        assertTrue(log.toString(StandardCharsets.UTF_8).contains("FAIL2"));
        assertFalse(Files.exists(dir.resolve("summary.tsv")));
    }

    @Test void existingDirectoryRemainsIntact() throws IOException {
        Path dir = Files.createDirectory(root.resolve("existing"));
        Path marker = Files.writeString(dir.resolve("keep.txt"), "retain");
        String[] args = {"summarize","--input",input(TWO).toString(),"--out",dir.toString()};
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(2, AlistatCli.run(args, stream, stream));
        }
        assertEquals("retain", Files.readString(marker));
        assertFalse(Files.exists(dir.resolve("summary.tsv")));
    }

    @Test void aggregateUsesReportedFamilyPercentagesWithoutWeightingBySize() throws IOException {
        Path file = input("average_identity_pct\tstatus\tpair_count\n25\tcompleted\t1\nNA\tNO_RESULT\t0\n100\tcompleted\t90\n");
        Path out = root.resolve("aggregate");
        assertEquals(0, AlistatCli.run(new String[]{"aggregate","--input",file.toString(),"--out",out.toString()},
                System.out,System.err));
        assertEquals(List.of("2\t1\t125\t62.5\t62.5"),rows(out,"aggregate"));
        assertEquals(List.of("25\t1","100\t1"),rows(out,"histogram"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("excluded"));
    }

    @ParameterizedTest
    @ValueSource(strings={"-1","101","NA","NaN","1.01","not-a-number"})
    void badPercentageFailsWithoutPartialBins(String bad) throws IOException {
        Path file = input("id\n45\n"+bad+"\n");
        Path out = root.resolve("bad-percentage");
        assertEquals(2, AlistatCli.run(new String[]{"aggregate","--column","id","--input",file.toString(),"--out",out.toString()},
                System.out,System.err));
        assertFalse(Files.exists(out.resolve("histogram.tsv")));
        assertFalse(Files.exists(out.resolve("aggregate.tsv")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("FAIL2"));
    }
}
