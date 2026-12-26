/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class SangerReportsCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream log = new ByteArrayOutputStream();
    private static final String REPORTS = "sample\tselfsm\tread_haps\tcoverage_15x\tproper_pairs\tmin_length\tnrd\n";
    private static final String SELF = "#SEQ_ID\tRG\tFREEMIX\n";
    private static final String HAPS = "SNP_PAIRS ERROR_PAIRS DOUBLE_ERROR_PAIR_COUNT DOUBLE_ERROR_FRACTION PASS_FAIL\n";
    private static final String FIRST = "A\tfirst.selfSM\t-\t0.95\t0.96\t101\t-\n";

    private void write(String name, String data) throws IOException {
        Files.writeString(dir.resolve(name), data);
    }

    private Path run(String rows, int code) throws IOException {
        Path manifest = dir.resolve("reports.tsv"), out = dir.resolve("result");
        Files.writeString(manifest, REPORTS + rows);
        try (var stream = new PrintStream(log)) {
            assertEquals(code, SevenBridgesQcCli.run(new String[]{"sanger", "--reports", manifest.toString(),
                    "--out", out.toString()}, stream, stream), log::toString);
        }
        String status = code == 0 ? "completed-with-warnings" : code == 3 ? "skipped" : "failed";
        assertEquals(Map.of("status", status, "exit_code", (long) code),
                SimpleJson.parse(Files.readString(out.resolve("analysis-status.json"))));
        if (code != 0) {
            String marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    @Test void exactCountsOverrideRoundedDisplayAndIndependentUpstreamFlag() throws IOException {
        write("first.selfSM", SELF + "A\tALL\t0.02\n");
        write("second.selfSM", SELF + "B\tALL\t0.02\n");
        write("below", HAPS + "500001 1001 1000 0.002 FAIL\n");
        write("tie", HAPS + "500000 1001 1000 0.002 PASS\n");
        Path out = run("A\tfirst.selfSM\tbelow\t0.95\t0.96\t101\t1/51\n"
                + "B\tsecond.selfSM\ttie\t0.95\t0.96\t101\t-\n", 0);
        assertEquals(List.of("sample\tfreemix\tdouble_error_fraction\tcoverage_15x\tproper_pairs\tmin_length\tnrd",
                "A\t0.02\t1000/500001\t0.95\t0.96\t101\t1/51",
                "B\t0.02\t1000/500000\t0.95\t0.96\t101\t-"), Files.readAllLines(out.resolve("metrics.tsv")));
        var decisions = Files.readAllLines(out.resolve("decisions.tsv"));
        assertEquals("A\tPASS\tPASS\tPASS\tPASS\tPROCEED\tPASS", decisions.get(1));
        assertEquals("B\tFAIL\tPASS\tPASS\tPASS\tFAIL\tNOT_REACHED", decisions.get(2));
        assertEquals("2\t1\t0\t0\t1\t1\t0\t0", Files.readAllLines(out.resolve("summary.tsv")).get(1));
        var sources = Files.readAllLines(out.resolve("sources.tsv"));
        assertEquals(6, sources.size());
        assertEquals(Set.of("line\trole\tsha256", "1\treports\t" + FollowupSupport.hash(dir.resolve("reports.tsv")),
                "2\tselfsm\t" + FollowupSupport.hash(dir.resolve("first.selfSM")),
                "2\tread_haps\t" + FollowupSupport.hash(dir.resolve("below")),
                "3\tselfsm\t" + FollowupSupport.hash(dir.resolve("second.selfSM")),
                "3\tread_haps\t" + FollowupSupport.hash(dir.resolve("tie"))), Set.copyOf(sources));
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        for (var message : List.of("ROUNDING", "UPSTREAM FAIL"))
            assertTrue(warnings.contains(message), warnings);
    }

    @Test void explicitDashAtOnePercentHoldsSample() throws IOException {
        write("first.selfSM", SELF + "A\tALL\t0.01\n");
        Path out = run(FIRST, 0);
        assertEquals("A\tMISSING\tPASS\tPASS\tPASS\tHOLD\tNOT_REACHED",
                Files.readAllLines(out.resolve("decisions.tsv")).get(1));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("HOLD"));
        assertEquals(3, Files.readAllLines(out.resolve("sources.tsv")).size());
    }

    @Test void unknownSampleNeedsIndependentReview() throws IOException {
        write("first.selfSM", SELF + "UNKNOWN_SM\tALL\t0.00093\n");
        Path out = run(FIRST.replace("A\t", "UNKNOWN_SM\t"), 0);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("UNBOUND SAMPLE"));
    }

    @Test void missingNamedReportSkipsEvenWhenAnotherSampleWasProcessed() throws IOException {
        write("first.selfSM", SELF + "A\tALL\t0.005\n");
        write("second.selfSM", SELF + "B\tALL\t0.02\n");
        run(FIRST + "B\tsecond.selfSM\tprivate_missing_file\t0.95\t0.96\t101\t-\n", 3);
        assertFalse(log.toString().contains("private_missing_file"));
    }

    @Test void mismatchedSampleCannotJoin() throws IOException {
        write("first.selfSM", SELF + "wrong_sample\tALL\t0.02\n");
        run(FIRST, 2);
        assertFalse(log.toString().contains("wrong_sample"));
    }

    @Test void readGroupCannotReplaceSampleAggregate() throws IOException {
        write("first.selfSM", SELF + "A\tRG1\t0.02\n");
        run(FIRST, 2);
    }

    @Test void duplicateSampleOnLastLineLeavesNoResults() throws IOException {
        write("first.selfSM", SELF + "A\tALL\t0.009\n");
        write("second.selfSM", SELF + "A\tALL\t0.02\n");
        run(FIRST + FIRST.replace("first.selfSM", "second.selfSM"), 2);
    }
}
