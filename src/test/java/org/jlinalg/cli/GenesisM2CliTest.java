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
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GenesisM2CliTest {
    @TempDir Path tmp;
    private int sequence;
    private static final String STATS = "SNP\tZ\tN\n";
    private static final String BOTH = STATS + "rs1\t1.2\t5000\nrs2\t-0.8\t5000\n";
    private static final String LD = "SNP\tCHR\tBP\tNstar\tLD.score.correct\tTaggingSNPs\tHM3\n";
    private static final String FIRST = "rs1\t1\t10000\t2\t1.2\trs1,rs2\t1\n";
    private static final String PANEL = LD + FIRST + "rs2\t1\t10200\t2\t1.2\trs2,rs1\t1\n";
    private static final String X_PANEL = LD + "rs1\t23\t4000000\t1\t1\trs1\t1\n"
            + "rs2\t25\t200000\t1\t1\trs2\t1\n";
    private static final String BOLT = "SNP\tCHR\tBP\tBETA\tSE\n"
            + "rs1\t23\t4000000\t0.24\t0.2\nrs2\t23\t200000\t-0.16\t0.2\n";

    private Path input(String contents) throws IOException {
        Path file = tmp.resolve("input-" + ++sequence + ".tsv");
        if (contents != null) Files.writeString(file, contents);
        return file;
    }

    private static String invoke(int expected, String... args) {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int code = GenesisM2Cli.run(args, stream, stream);
            assertEquals(expected, code, () -> List.of(args) + " " + log.toString(StandardCharsets.UTF_8));
        }
        return log.toString(StandardCharsets.UTF_8);
    }

    private void rejected(int expected, String op, String stats, String panel, String... options)
            throws IOException {
        Path dest = tmp.resolve("result-" + ++sequence);
        var args = new ArrayList<>(List.of(op, "--stats", input(stats).toString(), "--reference",
                input(panel).toString(), "--out", dest.toString()));
        args.addAll(op.equals("fit") ? List.of("--markers", "2", "--filter", "false")
                : List.of("--panel", "X"));
        args.addAll(List.of(options));
        String log = invoke(expected, args.toArray(String[]::new));
        String marker = expected == 3 ? "SKIP3" : "FAIL2";
        assertTrue(log.contains(marker), log);
        // Argument parsing may reject an option before opening a transaction.
        if (expected == 2 && !Files.exists(dest)) return;
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        assertFalse(Files.exists(dest.resolve("work")));
        try (var files = Files.list(dest)) {
            assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")), "Partial analysis table admitted");
        }
    }

    @Test void helpDescribesBothInputModes() {
        String text = invoke(0, "--help");
        assertTrue(text.contains("fit") && text.contains("r051") && text.contains("--reference"), text);
    }

    @Test void absentStudyOrLdInputSkipsAnalysis() throws IOException {
        rejected(3, "fit", null, PANEL);
        rejected(3, "fit", BOTH, null);
    }

    @Test void noOverlapOrOnlyOneMatchedLocusSkipsAnalysis() throws IOException {
        rejected(3, "fit", STATS + "rs3\t0.8\t5000\nrs4\t-1.1\t5000\n", PANEL);
        rejected(3, "fit", STATS + "rs1\t1.2\t5000\nrs3\t-1.1\t5000\n", PANEL);
    }

    @Test void malformedSummaryColumnsAndNonfiniteZFail() throws IOException {
        rejected(2, "fit", BOTH.replace("Z\tN", "BETA\tN"), PANEL);
        rejected(2, "fit", BOTH.replace("-0.8", "NaN"), PANEL);
    }

    @Test void nonpositiveSampleSizeFails() throws IOException {
        rejected(2, "fit", BOTH.replace("5000", "0"), PANEL);
        rejected(2, "fit", BOTH.replace("5000", "-1"), PANEL);
    }

    @Test void invalidReferenceChromosomeFails() throws IOException {
        rejected(2, "fit", BOTH, PANEL.replace("rs1\t1\t10000", "rs1\t0\t10000"));
    }

    @Test void duplicateReferenceIdFails() throws IOException {
        rejected(2, "fit", BOTH, PANEL + FIRST);
    }

    @Test void zeroBoltStandardErrorFailsBeforeEstimation() throws IOException {
        rejected(2, "r051", BOLT.replace("0.24\t0.2", "0.24\t0"), X_PANEL,
                "--n-nonpar", "5000", "--n-par", "4800");
    }

    @Test void sensitivityAndPanelSampleSizesAreMutuallyExclusive() throws IOException {
        rejected(2, "r051", BOLT, X_PANEL, "--sensitivity-n", "4900",
                "--n-nonpar", "5000", "--n-par", "4800");
    }

    @Test void unknownOptionCannotBeSilentlyIgnored() throws IOException {
        rejected(2, "fit", BOTH, PANEL, "--unknown-flag", "true");
    }
}
