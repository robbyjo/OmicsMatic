/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import com.google.gson.JsonParser;
import org.jlinalg.genetics.AdmixtureGraphDepth;
import org.jlinalg.genetics.AdmixtureGraphDepth.Edge;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.List;
import java.util.Map;

class AdmixTools2GraphCheckTest {
    @TempDir Path dir;

    @Test void maximumIsOverPathsRatherThanAllAncestralNodes() {
        // Events X and Y are on alternative paths to Z. A path to P meets two of the three.
        var edges = List.of(new Edge("Z", "P"), new Edge("X", "Z"), new Edge("Y", "Z"),
            new Edge("r", "a"), new Edge("r", "b"), new Edge("a", "X"), new Edge("b", "X"),
            new Edge("a", "Y"), new Edge("b", "Y"), new Edge("b", "Q"), new Edge("Y", "T"));
        assertEquals(Map.of("P", 2, "Q", 0, "T", 1), AdmixtureGraphDepth.forLeaves(edges));
    }

    @Test void rejectsCyclesIncludingDetachedCyclesAndMultipleRoots() {
        assertThrows(IllegalArgumentException.class, () -> AdmixtureGraphDepth.forLeaves(List.of(
            new Edge("r", "P"), new Edge("a", "b"), new Edge("b", "a"))));
        assertThrows(IllegalArgumentException.class, () -> AdmixtureGraphDepth.forLeaves(List.of(
            new Edge("r", "P"), new Edge("s", "Q"))));
        assertThrows(IllegalArgumentException.class, () -> AdmixtureGraphDepth.forLeaves(List.of()));
    }

    int run(Path out, String... extra) {
        var args = new java.util.ArrayList<>(List.of("graph-constraints", "--out", out.toString()));
        args.addAll(List.of(extra));
        var capture = new PrintStream(new ByteArrayOutputStream());
        return AdmixTools2GraphCheck.run(args.toArray(String[]::new), capture, capture);
    }

    @Test void reportsSourceBooleanAndUnmatchedNamesAtTheNormalCli() throws Exception {
        Path graph = Files.writeString(dir.resolve("edges.tsv"), "from\tto\tweight\nr\tA\t1\nr\tB\t1\nA\tP\t0.5\nB\tP\t0.5\nr\tQ\t1\n");
        Path bounds = Files.writeString(dir.resolve("bounds.tsv"), "max\tpop\tmin\nNA\tP\t1\n0\tP\tNA\n0\tunknown\t0\nNA\tQ\tNA\n");
        Path out = dir.resolve("mixed");
        assertEquals(0, run(out, "--graph", graph.toString(), "--admix-constraints", bounds.toString()));
        assertEquals(List.of("pop\tnadmix", "P\t1", "Q\t0"), Files.readAllLines(out.resolve("results.tsv")));
        assertTrue(Files.readString(out.resolve("constraint-checks.tsv")).contains("unknown\t0\t0\tNA\tunmatched"));
        var data = JsonParser.parseString(Files.readString(out.resolve("constraints.json"))).getAsJsonObject();
        assertFalse(data.get("satisfies_numadmix").getAsBoolean());
        assertEquals(1, data.get("unmatched").getAsInt());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("unknown"));

        Files.writeString(bounds, "pop\tmin\tmax\nmissing\tNA\t0\nP\t1\tInf\n");
        Path warning = dir.resolve("absent");
        assertEquals(0, run(warning, "--graph", graph.toString(), "--admix-constraints", bounds.toString()));
        assertTrue(JsonParser.parseString(Files.readString(warning.resolve("constraints.json")))
            .getAsJsonObject().get("satisfies_numadmix").getAsBoolean());
        assertEquals(2, run(out, "--graph", graph.toString())); // pre-existing result is preserved.
    }

    @Test void missingAndInvalidInputProduceActionableDiagnosticsWithoutResults() throws Exception {
        Path graph = dir.resolve("input");
        Path missing = dir.resolve("missing");
        assertEquals(3, run(missing, "--graph", graph.toString()));
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("SKIP3"));
        Files.writeString(graph, "from\tto\nr\tA\nr\tB\n");
        Path bad = Files.writeString(dir.resolve("bounds"), "pop\tmin\tmax\nA\tNA\tbroken\n");
        Path failed = dir.resolve("invalid");
        assertEquals(2, run(failed, "--graph", graph.toString(), "--admix-constraints", bad.toString()));
        assertFalse(Files.exists(failed.resolve("results.tsv")));
        assertTrue(Files.readString(failed.resolve("WARNINGS.md")).contains("broken"));
    }
}
