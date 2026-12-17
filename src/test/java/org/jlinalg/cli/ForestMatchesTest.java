/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ForestMatchesTest {
    @TempDir Path dir;
    private static final String HEADER = "id\ttrials\tmatches\tprobability\n";
    private final Map<String,Object> meta = new HashMap<>();
    private final List<String> warnings = new ArrayList<>();

    private List<String> run(String text) throws IOException {
        Path input = Files.writeString(dir.resolve("input.tsv"), text);
        ForestMatches.evaluate(input, dir, meta, warnings);
        var lines = Files.readAllLines(dir.resolve("matches.tsv"));
        assertEquals("id\ttrials\tmatches\tprobability\tp\tadjusted", lines.get(0));
        return lines.subList(1, lines.size());
    }

    private void check(String line, String id, double p, double adjusted) {
        var fields = line.split("\t", -1);
        assertEquals(6, fields.length);
        assertEquals(id, fields[0]);
        assertEquals(p, Double.parseDouble(fields[4]), p * 1e-12);
        assertEquals(adjusted, Double.parseDouble(fields[5]), adjusted * 1e-12);
    }

    @Test void includesTheObservedCountAndKeepsATestAtItsNullMean() throws IOException {
        var rows = run(HEADER + "mid\t4\t2\t.5\n");
        assertEquals(1, rows.size());
        assertTrue(rows.get(0).startsWith("mid\t4\t2\t0.5\t"));
        check(rows.get(0), "mid", 11.0 / 16, 11.0 / 16);
    }

    @Test void preservesOrderAndCombinesTiesInASingleFamily() throws IOException {
        var rows = run(HEADER + "z\t2\t2\t.2\nb\t1\t1\t.01\na\t1\t1\t.04\nd\t3\t0\t1e-3\n");
        assertEquals(4, rows.size());
        check(rows.get(0), "z", .04, .04 * 4 / 3);
        check(rows.get(1), "b", .01, .04);
        check(rows.get(2), "a", .04, .04 * 4 / 3);
        check(rows.get(3), "d", 1, 1);
        assertEquals(4, meta.get("family_size"));
        assertEquals("greater", meta.get("alternative"));
        assertTrue(warnings.isEmpty());
    }

    @Test void adjustsUsingTheMinimumAtHigherRanks() throws IOException {
        var rows = run(HEADER + "c\t1\t1\t.03\na\t1\t1\t.02\nb\t1\t1\t.02\n");
        check(rows.get(0), "c", .03, .03);
        check(rows.get(1), "a", .02, .03);
        check(rows.get(2), "b", .02, .03);
    }

    @Test void acceptsDegenerateDistributionsAndZeroMatches() throws IOException {
        var rows = run(HEADER + "a\t9\t0\t0\nb\t4\t1\t0\nc\t9\t9\t1\nd\t8\t0\t1\n");
        check(rows.get(0), "a", 1, 1);
        check(rows.get(1), "b", 0, 0);
        check(rows.get(2), "c", 1, 1);
        check(rows.get(3), "d", 1, 1);
        assertTrue(warnings.isEmpty());
    }

    @Test void calculatesATinyTailDirectly() throws IOException {
        var rows = run(HEADER + "all\t1000\t1000\t.5\n");
        double tail = Math.scalb(1.0, -1000);
        check(rows.get(0), "all", tail, tail);
        assertTrue(warnings.isEmpty());
    }

    @Test void preservesAnAdjustedSubnormalWhenRawTailUnderflows() throws IOException {
        var rows = run(HEADER + "all\t1076\t1076\t.5\nb\t1\t0\t.5\nc\t1\t0\t.5\nd\t1\t0\t.5\n");
        check(rows.get(0), "all", 0, Double.MIN_VALUE);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("underflow")));
    }

    @Test void rejectsInvalidCountsOrProbabilitiesBeforeWriting() {
        for (String bad : new String[]{"0\t0\t.5", "-1\t0\t.5", "3.0\t1\t.5", "1\t2\t.5", "1\t-1\t.5",
                "2\t.1\t.5", "2147483648\t1\t.5", "2\t1\t", "2\t1\tNaN", "2\t1\tInfinity",
                "2\t1\t-1e-500", "2\t1\t1e-500", "2\t1\t1.00000000000000001", "2\t1\t.999999999999999999"}) {
            assertThrows(IOException.class, () -> run(HEADER + "a\t2\t1\t.5\nb\t" + bad + "\n"), bad);
        }
        assertFalse(Files.exists(dir.resolve("matches.tsv")));
    }

    @Test void rejectsMissingExtraOrReorderedColumnsAndDuplicateOrEmptyIds() {
        for (String invalid : new String[]{HEADER, "id\tmatches\ttrials\tprobability\na\t1\t2\t.1\n",
                "id\ttrials\tmatches\na\t1\t1\n", "id\ttrials\tmatches\tprobability\tx\na\t1\t1\t.5\t1\n",
                HEADER + "\t2\t1\t.5\n", HEADER + "a\t2\t1\t.5\na\t1\t0\t.2\n",
                HEADER + "a\t2\t1\n", HEADER + "a\t2\t1\t.5\tunexpected\n"}) {
            assertThrows(IOException.class, () -> run(invalid));
        }
        assertFalse(Files.exists(dir.resolve("matches.tsv")));
    }
}
