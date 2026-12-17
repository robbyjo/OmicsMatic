/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class GoodPeaksCliTest {
    @TempDir Path dir;
    private static final String TOTALS = "id VEH_sum DB_sum VEH_max DB_max\n";

    private Path run(int code, String mode, String profile, String data) throws IOException {
        Path input = dir.resolve("input.tsv"), out = dir.resolve("results");
        if (data != null) Files.writeString(input, data.replace(' ', '\t'));
        var args = new ArrayList<>(List.of(mode, "--input", input.toString(), "--out", out.toString()));
        if (profile != null) args.addAll(List.of("--profile", profile));
        var log = new ByteArrayOutputStream();
        try (var s = new PrintStream(log)) {
            assertEquals(code, GoodPeaksCli.run(args.toArray(String[]::new), s, s), log::toString);
        }
        if (code != 0) {
            assertTrue(log.toString().contains(code == 3 ? "SKIP3" : "FAIL2"));
            for (String name : List.of("scores", "changes", "summits", "summary"))
                assertFalse(Files.exists(out.resolve(name + ".tsv")));
        } else {
            assertTrue(Files.isRegularFile(out.resolve("WARNINGS.md")));
        }
        return out;
    }

    @Test void scoreCutoffPrecedesConsensus() throws IOException {
        Path out = run(0, "screen", "p163", "id score\na 7.5\nb 7.50001\nc 0\n");
        assertEquals(List.of("id\tscore\tdecision", "a\t7.5\texclude", "b\t7.50001\tkeep", "c\t0.0\texclude"),
                Files.readAllLines(out.resolve("scores.tsv")));
    }

    @Test void strictSummitAndFoldBothWays() throws IOException {
        Path out = run(0, "compare", "p163", TOTALS + "a 6 100 2 3\nb 4 16 4 2\nc 16 4 3 4\n"
                + "d 0 5 0 5\ne 5 .25 5 .25\nf 1 3.1 1 3.1\n");
        var changes = Files.readAllLines(out.resolve("changes.tsv"));
        assertEquals(6, changes.size());
        assertTrue(changes.get(1).endsWith("\t4.0\t2.0\tUnchanged"));
        assertTrue(changes.get(2).endsWith("\t0.25\t-2.0\tUnchanged"));
        assertTrue(changes.get(3).endsWith("\tGained"));
        assertTrue(changes.get(4).endsWith("\tLost"));
        assertEquals("a\t3.0\texclude", Files.readAllLines(out.resolve("summits.tsv")).get(1));
        assertEquals("Unchanged\t3\t5\t0.6", Files.readAllLines(out.resolve("summary.tsv")).get(3));
    }

    @Test void matchesRAtReciprocalThree() throws IOException {
        Path out = run(0, "compare", "script-default", TOTALS + "a 2 6 2 6\nb 6 2 6 2\n");
        var labels = Files.readAllLines(out.resolve("changes.tsv"));
        assertTrue(labels.get(1).endsWith("\tUnchanged"));
        // R 4.6.1 rounds log2(1/3) below -log2(3).
        assertTrue(labels.get(2).endsWith("\tLost"));
    }

    @Test void emptyComparisonReported() throws IOException {
        Path out = run(0, "compare", "chip-note", TOTALS + "a 100 30 15 10\n");
        assertEquals("Gained\t0\t0\tNA", Files.readAllLines(out.resolve("summary.tsv")).get(1));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No summary passed"));
    }

    @Test void alternateSummit() throws IOException {
        Path out = run(0, "compare", "alternate", TOTALS + "a 2.5 20 2.5 2.6\n");
        assertTrue(Files.readString(out.resolve("changes.tsv")).contains("\tGained"));
    }

    @Test void labelOnly() throws IOException {
        Path out = run(0, "summarize", null, "id Change\na Lost\nb Lost\nc Gained\n");
        assertEquals("Unchanged\t0\t3\t0.0", Files.readAllLines(out.resolve("summary.tsv")).get(3));
        assertFalse(Files.exists(out.resolve("changes.tsv")));
    }

    @Test void missingFile() throws IOException { run(3, "compare", "p163", null); }
    @Test void profileRequired() throws IOException { run(2, "screen", null, "id score\na 33\n"); }
    @Test void unknownProfile() throws IOException { run(2, "screen", "other", "id score\na 33\n"); }
    @Test void emptyFile() throws IOException { run(2, "screen", "p163", "id score\n"); }
    @Test void invalidLabel() throws IOException { run(2, "summarize", null, "id Change\na lost\n"); }

    @ParameterizedTest
    @ValueSource(strings = {"a 5 6 2 3", "b 3 4 -1 2", "b NA 5 3 5", "b 0 NaN 2 3", "b 4 0 3 Infinity",
            "NA 1 2 3 4", "b 0 1 4", "b 1 2 3 4 5"})
    void badRowRollsBackOutputs(String row) throws IOException {
        run(2, "compare", "p163", TOTALS + "a 20 4 10 1\n" + row + "\n");
    }
}
