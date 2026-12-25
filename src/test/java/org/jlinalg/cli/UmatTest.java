/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class UmatTest {
    @TempDir Path directory;
    private Path matrix, labels, order;
    private static final String MATRIX = "obs_id\tPC1\tPC2\tPC3\n"
            + "z\t-35\t0\t0\na\t0\t0\t0\nd\t1\t0\t0\ny\t-24\t0\t0\nx\t1.125\t0\t0\n"
            + "b\t10\t0\t0\ne\t2.5\t0\t0\nf\t9\t0\t0\ng\t7.25\t0\t0\n";
    private static final String STAGES = "obs_id\tstage_id\n"
            + "a\tMid\nb\tMid\nd\tLast\ne\tLast\nf\tLast\ng\tLast\nx\tFirst\ny\tFirst\nz\tFirst\n";
    private static final String ORDER = "First\nMid\nLast\n";
    private static final String RATIOS = "component\tvariance_ratio\nPC1\t0.25\nPC2\t0.25\nPC3\t0.125\n";
    private static final List<String> IDS = List.of("z","a","d","y","x","b","e","f","g");
    private static final List<String> PRODUCTS = List.of("results.tsv", "nodes.tsv", "distances.tsv", "graph.tsv", "pairs.tsv");

    @BeforeEach void inputs() throws IOException {
        matrix = Files.writeString(directory.resolve("pcs.tsv"), MATRIX);
        labels = Files.writeString(directory.resolve("stages.tsv"), STAGES);
        order = Files.writeString(directory.resolve("order.txt"), ORDER);
    }

    private Path run(String name, int expected, String... extra) throws IOException {
        Path out = directory.resolve(name);
        var args = new ArrayList<>(List.of("--method", "umat", "--engine", "java", "--matrix", matrix.toString(),
                "--stages", labels.toString(), "--stage-order", order.toString(), "--neighbors", "3",
                "--init", "random", "--epochs", "30", "--out", out.toString()));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, CellEmbeddingCli.run(args.toArray(String[]::new), stream, stream),
                    () -> name + "\n" + log.toString(UTF_8));
        }
        if (expected != 0) {
            assertFalse(log.toString(UTF_8).isBlank(), name);
            for (String file : PRODUCTS) assertFalse(Files.exists(out.resolve(file)), name + " " + file);
            assertFalse(Files.exists(out.resolve("initial.tsv")), name);
            assertFalse(Files.exists(out.resolve("work")), name);
            if (Files.exists(out))
                assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank(), name);
        }
        return out;
    }

    private static Map<String,Double> edges(Path out, boolean graph) throws IOException {
        var rows = Files.readAllLines(out.resolve(graph ? "graph.tsv" : "distances.tsv"));
        assertEquals("source\ttarget\t" + (graph ? "weight" : "distance"), rows.get(0));
        var edges = new HashMap<String,Double>();
        for (String row : rows.subList(1, rows.size())) {
            String[] fields = row.split("\t", -1);
            assertEquals(3, fields.length, row);
            int i = IDS.indexOf(fields[0]), j = IDS.indexOf(fields[1]);
            assertTrue(i >= 0 && j >= 0 && (graph ? i < j : i != j), row);
            double value = Double.parseDouble(fields[2]);
            assertTrue(Double.isFinite(value) && value > 0 && (!graph || value <= 1.000001), row);
            assertNull(edges.put(fields[0] + fields[1], value), row);
        }
        return edges;
    }

    @Test void adjacentPairBlocksOverwriteSharedEntriesIncludingZeros() throws IOException {
        Path forward = run("forward", 0);
        assertEquals(3, Files.readAllLines(forward.resolve("pairs.tsv")).size());
        // k=3 includes self. In First+Mid, a and b select x and each other.
        // In Mid+Last, two Last points displace the other Mid point for each.
        // Overwriting their block must remove a-b while leaving a-x and b-x intact.
        Map<String,Double> distances = edges(forward, false);
        assertEquals(Map.ofEntries(
                Map.entry("zy", 11.0), Map.entry("za", 35.0), Map.entry("yz", 11.0), Map.entry("ya", 24.0),
                Map.entry("xa", 1.125), Map.entry("xb", 8.875), Map.entry("ax", 1.125), Map.entry("bx", 8.875),
                Map.entry("ad", 1.0), Map.entry("ae", 2.5), Map.entry("bf", 1.0), Map.entry("bg", 2.75),
                Map.entry("da", 1.0), Map.entry("de", 1.5), Map.entry("ed", 1.5), Map.entry("ea", 2.5),
                Map.entry("fb", 1.0), Map.entry("fg", 1.75), Map.entry("gf", 1.75), Map.entry("gb", 2.75)),
                distances);
        Map<String,Double> graph = edges(forward, true);
        assertEquals(Set.of("zy", "za", "ay", "ax", "xb", "ad", "ae", "de", "bf", "bg", "fg"), graph.keySet());
        assertEquals(1.0, graph.get("ax"), 1e-6);
        assertEquals(1.0, graph.get("ad"), 1e-6);
        // d and x are closest in the complete matrix, but their stages are nonadjacent.
        assertFalse(graph.containsKey("dx"));
        Files.writeString(order, "Last\nMid\nFirst\n");
        Path reverse = run("reverse", 0);
        var expected = new HashMap<>(distances);
        expected.put("ab", 10.0);
        expected.put("ba", 10.0);
        assertEquals(expected, edges(reverse, false));
        assertTrue(edges(reverse, true).containsKey("ab"));
    }

    @Test void stageKeysPreserveInputOrderAndSeededReplay() throws IOException {
        Path first = run("first", 0, "--seed", "123456");
        Files.writeString(labels, "obs_id\tstage_id\nz\tFirst\na\tMid\nd\tLast\ny\tFirst\nx\tFirst\n"
                + "b\tMid\ne\tLast\nf\tLast\ng\tLast\n");
        Path replay = run("replay", 0, "--seed", "123456");
        for (String file : PRODUCTS)
            assertEquals(-1L, Files.mismatch(first.resolve(file), replay.resolve(file)), file);
        assertEquals(IDS, UmapTables.nodes(first.resolve("nodes.tsv")));
        var rows = Files.readAllLines(first.resolve("results.tsv"));
        assertEquals("obs_id\tUMAP1\tUMAP2", rows.get(0));
        assertEquals(IDS.size() + 1, rows.size());
        for (int i = 0; i < IDS.size(); i++) {
            String[] record = rows.get(i + 1).split("\t", -1);
            assertEquals(3, record.length);
            assertEquals(IDS.get(i), record[0]);
            assertTrue(Double.isFinite(Double.parseDouble(record[1])));
            assertTrue(Double.isFinite(Double.parseDouble(record[2])));
        }
    }

    @Test void halfThresholdExcludesTheComponentReachingExactlyHalf() throws IOException {
        Files.writeString(matrix, MATRIX.replace("a\t0\t0\t0", "a\t0\t80\t1"));
        Path ratios = Files.writeString(directory.resolve("ratios.tsv"), RATIOS);
        Path fixed = run("fixed", 0, "--pcs", "1");
        Path auto = run("auto", 0, "--variance-ratios", ratios.toString());
        assertEquals(1.0, edges(fixed, false).get("ad"), 1e-6);
        for (String file : List.of("distances.tsv", "graph.tsv", "results.tsv"))
            assertEquals(-1L, Files.mismatch(fixed.resolve(file), auto.resolve(file)), file);
        assertNotEquals(edges(fixed, false), edges(run("two", 0, "--pcs", "2"), false));
    }

    @Test void twoOccupiedStagesGiveOnePairAndZeroDistancesAreOmitted() throws IOException {
        Files.writeString(labels, STAGES.replace("Last", "Mid"));
        Files.writeString(order, "First\nMid\n");
        Files.writeString(matrix, MATRIX.replace("x\t1.125", "x\t1"));
        Path out = run("two-stage", 0);
        assertEquals(2, Files.readAllLines(out.resolve("pairs.tsv")).size());
        var distances = edges(out, false);
        assertFalse(distances.containsKey("xd"));
        assertFalse(distances.containsKey("dx"));
        assertTrue(edges(out, true).containsKey("dx"));
    }

    @Test void requireExactKeysAndOrderedOccupiedStages() throws IOException {
        int i = 0;
        for (String s : List.of(STAGES + "a\tMid\n", STAGES + "unknown\tLast\n",
                STAGES.replace("x\tFirst\n", ""), STAGES.replace("b\tMid", "b\tOther"),
                STAGES.replace("a\tMid", "a\t"), STAGES.replace("stage_id", "other"))) {
            Files.writeString(labels, s);
            run("labels-" + i++, 2);
        }
        Files.writeString(labels, STAGES);
        for (String s : List.of("First\nMid\n", ORDER + "Mid\n", ORDER + "Absent\n", "First\n\nMid\nLast\n")) {
            Files.writeString(order, s);
            run("order-" + i++, 2);
        }
        Files.writeString(order, "Mid\n");
        Files.writeString(labels, STAGES.replace("Last", "Mid").replace("First", "Mid"));
        run("one-stage", 2);
    }

    @Test void rejectAmbiguousOrUnusableComponentSelections() throws IOException {
        Path ratios = Files.writeString(directory.resolve("ratios.tsv"), RATIOS);
        run("ambiguous", 2, "--pcs", "1", "--variance-ratios", ratios.toString());
        run("none", 2, "--pcs", "0");
        run("too-many", 2, "--pcs", "4");
        int i = 0;
        for (String text : List.of(RATIOS.replace("PC1\t0.25", "PC1\t0.5"),
                RATIOS.replace("0.25", "0.125"), RATIOS.replace("PC2", "PC1"),
                RATIOS.replace("PC3\t0.125\n", ""), RATIOS.replace("PC2", "PC4"),
                RATIOS.replace("PC1", "tmp").replace("PC2", "PC1").replace("tmp", "PC2"),
                RATIOS.replace("0.125", "NaN"))) {
            Files.writeString(ratios, text);
            run("variance-" + i++, 2, "--variance-ratios", ratios.toString());
        }
    }

    @Test void absentInputsSkipWithoutPartialGraphOrLayout() throws IOException {
        Path missing = directory.resolve("missing.tsv");
        run("no-ratios", 3, "--variance-ratios", missing.toString());
        Path matrixInput = matrix, labelsInput = labels;
        matrix = missing;
        run("no-matrix", 3);
        matrix = matrixInput;
        labels = missing;
        run("no-labels", 3);
        labels = labelsInput;
        order = missing;
        run("no-order", 3);
    }
}
