/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Vest4BenchmarksTest {
    @TempDir Path dir;

    int run(String operation, String input, String result, String... options) {
        var args = new ArrayList<>(List.of("vest4", operation, "--input", dir.resolve(input).toString(),
                "--out", dir.resolve(result).toString(), "--no-config"));
        args.addAll(List.of(options));
        try (var sink = new PrintStream(OutputStream.nullOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new), sink, sink);
        }
    }

    @Test void calibrationUsesInclusiveCutoffsAndReportsMissingScores() throws IOException {
        double[] cutoffs = {0.302, 0.449, 0.764, 0.861, 0.965};
        String[][] expected = {
            {"BP4_moderate", "BP4_moderate", "BP4_supporting"},
            {"BP4_supporting", "BP4_supporting", "indeterminate"},
            {"indeterminate", "PP3_supporting", "PP3_supporting"},
            {"PP3_supporting", "PP3_moderate", "PP3_moderate"},
            {"PP3_moderate", "PP3_strong", "PP3_strong"}
        };
        for (int i = 0; i < cutoffs.length; i++) {
            double x = cutoffs[i];
            assertArrayEquals(expected[i], new String[]{Vest4Benchmarks.category(Math.nextDown(x)),
                    Vest4Benchmarks.category(x), Vest4Benchmarks.category(Math.nextUp(x))});
        }
        Files.writeString(dir.resolve("raw"), "id\tVEST4_score\nx\t0\ny\t1\nz\t.\nw\tNA\n");
        assertEquals(0, run("evidence", "raw", "bins", "--score", "VEST4_score", "--id", "id"));
        var rows = Files.readAllLines(dir.resolve("bins/evidence.tsv"));
        assertEquals("1\tx\t0\tpejaver-2022\tBP4_moderate", rows.get(1));
        assertEquals("2\ty\t1\tpejaver-2022\tPP3_strong", rows.get(2));
        assertEquals("4\tw\t\tpejaver-2022\tmissing_score", rows.get(4));
        assertTrue(Files.readString(dir.resolve("bins/WARNINGS.md")).contains("2 rows"));
    }

    @Test void invalidScoreOrRankRollsBackAndMissingPrerequisiteIsActionable() throws IOException {
        int i = 0;
        for (String value : List.of("-0.001", "1.1", "Inf", "0.2;0.9", "0.1,0.2", "abc")) {
            String name = "bad" + i++;
            Files.writeString(dir.resolve("raw"), "score\n0.5\n" + value + "\n");
            assertEquals(2, run("evidence", "raw", name, "--score", "score"));
            assertFalse(Files.exists(dir.resolve(name + "/evidence.tsv")));
            assertTrue(Files.readString(dir.resolve(name + "/WARNINGS.md")).contains("FAIL2"));
        }
        Files.writeString(dir.resolve("rank"), "VEST4_rankscore\n0.81\n");
        assertEquals(2, run("evidence", "rank", "rank-bins", "--score", "VEST4_rankscore"));
        assertEquals(3, run("evidence", "absent", "skip", "--score", "score"));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("SKIP3"));
    }

    @Test void precisionAtTheCappedTieUsesAllTiedControls() throws IOException {
        Files.writeString(dir.resolve("cases"), "label\tscore\n1\t.99\n1\t.9\n1\t.9\n0\t.9\n");
        assertEquals(0, run("benchmark", "cases", "cap", "--score", "score", "--label", "label", "--max-positives", "2"));
        var fields = Files.readAllLines(dir.resolve("cap/metrics.tsv")).get(1).split("\t");
        assertEquals((1.0 + 0.75) / 2, Double.parseDouble(fields[8]));
        assertEquals((1.0 + 2.0/3) / 2, Double.parseDouble(fields[9]));
    }

    @Test void packagedCommandRoutesGroupedRankingAndContingencies() throws IOException {
        Files.writeString(dir.resolve("cohort"), "gene\tunit\tcase\tscore\nG\ta\t1\t0.9\nG\ta\t1\t0.3\nG\tb\t0\t0.9\nG\tc\t0\t.\n");
        assertEquals(0, run("benchmark", "cohort", "ranked", "--group", "gene", "--unit", "unit",
                "--score", "score", "--label", "case", "--max-positives", "1"));
        var fields = Files.readAllLines(dir.resolve("ranked/metrics.tsv")).get(1).split("\t");
        assertArrayEquals(new String[]{"G","3","1","1","1","0.5","0.5","1","0.5","0.5"}, fields);
        Files.writeString(dir.resolve("counts"), "phenotype\tmodel\ta\tb\tc\td\nonset\tVEST4\t8\t2\t4\t6\n");
        assertEquals(0, run("severity-odds", "counts", "odds"));
        var odds = Files.readAllLines(dir.resolve("odds/odds.tsv")).get(1).split("\t");
        assertEquals(6.0, Double.parseDouble(odds[6]), 1e-12);
    }
}
