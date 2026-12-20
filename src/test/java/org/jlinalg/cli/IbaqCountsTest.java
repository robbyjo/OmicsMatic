/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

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
import static org.junit.jupiter.api.Assertions.*;

/** Artificial length and delimiter patterns only. No reference data or search software. */
class IbaqCountsTest {
    private static final String IDS = "Protein IDs\n";
    private static final String HEADER = "Protein IDs\tobservable_peptides";
    private static final String MEASUREMENTS = "sample\tprotein_id\tmeasurement\tintensity\n";
    private static final String ONE = ">SYN1\n" + "A".repeat(7) + "\n";
    @TempDir Path root;
    private int runNumber;

    private String file(String suffix, String text) throws IOException {
        Path path = Files.createTempFile(root, "fixture-", suffix);
        if (suffix.endsWith(".gz")) {
            try (var out = new GZIPOutputStream(Files.newOutputStream(path))) {
                out.write(text.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(path, text);
        return path.toString();
    }

    private String table(String text) throws IOException {
        return file(".tsv", text);
    }

    private Path run(int expected, String... args) throws IOException {
        Path out = root.resolve("run-" + ++runNumber);
        var command = new ArrayList<>(List.of(args));
        command.addAll(List.of("--out", out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            int status = ReporterQuantCli.run(command.toArray(String[]::new), stream, stream);
            assertEquals(expected, status, bytes.toString(StandardCharsets.UTF_8));
        }
        assertFalse(Files.exists(out.resolve("work")));
        if (expected != 0) {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString(StandardCharsets.UTF_8).contains(marker));
            if (Files.exists(out)) {
                assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
                assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
            }
            for (String name : List.of("counts.tsv", "denominator-audit.tsv", "ibaq.tsv", "protein-groups.tsv"))
                assertFalse(Files.exists(out.resolve(name)), name);
        }
        return out;
    }

    private Path counts(int code, String groups, String fasta, String... extra) throws IOException {
        var args = new ArrayList<>(List.of("ibaq-counts", "--proteins", table(groups),
                "--fasta", file(".fasta", fasta), "--enzyme", "trypsin-p", "--min-length", "7"));
        args.addAll(List.of(extra));
        return run(code, args.toArray(String[]::new));
    }

    private void checkCounts(Path out, String... rows) throws IOException {
        var expected = new ArrayList<>(List.of(HEADER));
        expected.addAll(List.of(rows));
        assertEquals(expected, Files.readAllLines(out.resolve("counts.tsv")));
        assertTrue(Files.readAllLines(out.resolve("denominator-audit.tsv")).size() > 1);
    }

    private static String block(int length, char end) {
        return "A".repeat(length - 1) + end;
    }

    @ParameterizedTest
    @CsvSource({"6,5", "7,4"})
    void inclusiveBoundsRepeatedOccurrencesAndFinalUnterminatedBlock(int min, int expected) throws IOException {
        String pattern = block(5, 'K') + block(6, 'R') + block(7, 'K').repeat(2)
                + block(30, 'R') + block(31, 'K') + "A".repeat(9);
        Path out = run(0, "ibaq-counts", "--proteins", table(IDS + "SYN1\n"),
                "--fasta", file(".fasta", ">SYN1 synthetic\n" + pattern),
                "--enzyme", "trypsin-p", "--min-length", Integer.toString(min));
        checkCounts(out, "SYN1\t" + expected);
        assertFalse(Files.exists(out.resolve("ibaq.tsv")));
        assertFalse(Files.exists(out.resolve("protein-groups.tsv")));
    }

    @ParameterizedTest
    @CsvSource({"trypsin,1", "trypsin-p,3"})
    void lookAheadAcrossWrappedLinesInGzip(String enzyme, int expected) throws IOException {
        String pattern = block(7, 'K') + "\nP" + block(6, 'R') + "\nP" + "A".repeat(6);
        Path out = run(0, "ibaq-counts", "--proteins", table(IDS + "SYN1\n"),
                "--fasta", file(".fasta.gz", ">SYN1\n" + pattern + "\n"),
                "--enzyme", enzyme, "--min-length", "7");
        checkCounts(out, "SYN1\t" + expected);
    }

    @Test void countsInitialMAsPartOfTheFirstBlockOnly() throws IOException {
        String fasta = ">LO\nM" + block(6, 'K') + block(7, 'R') + "\n"
                + ">HI\nM" + block(30, 'K') + block(7, 'R') + "\n";
        checkCounts(counts(0, IDS + "LO\nHI\n", fasta), "LO\t2", "HI\t1");
    }

    @Test void leadingGroupKeepsFullKeyUsesOnlyFirstIdAndRetainsIsoforms() throws IOException {
        String fasta = ">sp|SYN1|A synthetic\n" + block(7, 'R').repeat(3)
                + "\n>PLAIN description\n" + block(7, 'K')
                + "\n>tr|SYN1-2|B synthetic\n" + block(8, 'R').repeat(2) + "\n";
        Path out = counts(0, IDS + "SYN1-2;UNLISTED\nSYN1\nPLAIN\n", fasta, "--group-policy", "leading");
        checkCounts(out, "SYN1-2;UNLISTED\t2", "SYN1\t3", "PLAIN\t1");
    }

    @Test void directAndTwoStageQuantificationAgreeForMissingZeroAndRepeatedSignals() throws IOException {
        String groups = table(IDS + "SYN1\nSYN2\n");
        String fasta = file(".fasta", ONE + ">SYN2\n" + block(8, 'K').repeat(2) + "\n");
        String input = table(MEASUREMENTS + "s\tSYN2\tm1\t25\ns\tSYN2\tm2\t15\n"
                + "t\tSYN1\tm1\t0\nt\tSYN2\tm2\tNA\n");
        Path prepared = run(0, "ibaq-counts", "--proteins", groups, "--fasta", fasta,
                "--enzyme", "trypsin", "--min-length", "6");
        Path staged = run(0, "ibaq", "--input", input, "--proteins", prepared.resolve("counts.tsv").toString());
        Path direct = run(0, "ibaq", "--input", input, "--proteins", groups, "--fasta", fasta,
                "--enzyme", "trypsin", "--min-length", "6");
        checkCounts(direct, "SYN1\t1", "SYN2\t2");
        assertEquals(List.of("Protein IDs\ts\tt", "SYN1\tNA\t0.0", "SYN2\t20.0\tNA"),
                Files.readAllLines(direct.resolve("protein-groups.tsv")));
        for (String name : List.of("protein-groups.tsv", "ibaq.tsv"))
            assertEquals(Files.readAllLines(staged.resolve(name)), Files.readAllLines(direct.resolve(name)));
    }

    @Test void suppliedCountsMustAgreeEvenWhenPositive() throws IOException {
        checkCounts(counts(0, HEADER + "\nSYN1\t1\n", ONE), "SYN1\t1");
        counts(2, HEADER + "\nSYN1\t2\n", ONE);
    }

    @Test void noImplicitChoiceOfGroupRepresentative() throws IOException {
        counts(2, IDS + "SYN1;SYN2\n", ONE);
        counts(2, IDS + "SYN1;SYN2\n", ONE, "--group-policy", "longest");
        counts(2, IDS + "ABSENT;SYN1\n", ONE, "--group-policy", "leading");
    }

    @ParameterizedTest
    @ValueSource(strings={"SYN1\nSYN1\n", ";SYN1\n", "SYN1;;SYN2\n", "SYN1;\n", "SYN1-2\n", "SYN\n"})
    void rejectDuplicateMalformedOrUnmatchedGroups(String rows) throws IOException {
        counts(2, IDS + rows, ONE, "--group-policy", "leading");
    }

    @Test void rejectDuplicateSelectedIdsAndAccessionsAcrossHeaderTypes() throws IOException {
        counts(2, IDS + "SYN1\n", ONE + ONE);
        counts(2, IDS + "SYN1\n", ">sp|SYN1|A\n" + block(7, 'K')
                + "\n>tr|SYN1|B\n" + block(8, 'K') + "\n");
    }

    @Test void invalidSelectedRecordAndZeroDenominatorAreFatal() throws IOException {
        for (String text : List.of(block(7, 'K'), ">SYN1\n", ">SYN1\n" + "A".repeat(6),
                ">SYN1\n" + "A".repeat(31), ">SYN1\n" + block(7, 'K') + "X".repeat(7)))
            counts(2, IDS + "SYN1\n", text);
    }

    @Test void bothModesRequireExplicitValidSettingsWhenUsingFasta() throws IOException {
        String groups = table(IDS + "SYN1\n"), fasta = file(".fasta", ONE);
        String input = table(MEASUREMENTS + "s\tSYN1\tm1\t10\n");
        for (String mode : List.of("ibaq", "ibaq-counts")) {
            for (var settings : List.of(List.of("--enzyme", "trypsin"), List.of("--min-length", "7"),
                    List.of("--enzyme", "other", "--min-length", "7"),
                    List.of("--enzyme", "trypsin-p", "--min-length", "8"))) {
                var args = new ArrayList<>(List.of(mode, "--proteins", groups, "--fasta", fasta));
                if (mode.equals("ibaq")) args.addAll(List.of("--input", input));
                args.addAll(settings);
                run(2, args.toArray(String[]::new));
            }
        }
    }

    @ParameterizedTest
    @CsvSource({"--enzyme,trypsin", "--min-length,7", "--group-policy,leading"})
    void suppliedCountsOnlyRejectUnusedSettings(String key, String value) throws IOException {
        run(2, "ibaq", "--input", table(MEASUREMENTS + "s\tSYN1\tm1\t10\n"),
                "--proteins", table(HEADER + "\nSYN1\t1\n"), key, value);
    }

    @Test void missingFilesSkipAndBadMeasurementWithholdsAlreadyComputedCounts() throws IOException {
        String absent = root.resolve("absent").toString();
        String groups = table(IDS + "SYN1\n"), fasta = file(".fasta", ONE);
        run(3, "ibaq-counts", "--proteins", groups, "--fasta", absent,
                "--enzyme", "trypsin", "--min-length", "7");
        run(3, "ibaq", "--input", absent, "--proteins", groups, "--fasta", fasta,
                "--enzyme", "trypsin", "--min-length", "7");
        run(2, "ibaq", "--input", table(MEASUREMENTS + "s\tSYN1\tm1\t-1\n"),
                "--proteins", groups, "--fasta", fasta, "--enzyme", "trypsin", "--min-length", "7");
    }
}
