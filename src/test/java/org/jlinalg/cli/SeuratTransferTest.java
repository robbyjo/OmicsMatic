/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class SeuratTransferTest {
    @TempDir Path dir;
    private int sequence;
    private static final String QUERY = "cell PC1 PC2\n01 0 1\n1 2 1\nt 7 1\nx 16 1\ns 5 1\n";
    // The query 01 has three anchors. Its second one has zero score but consumes a slot.
    private static final String ANCHORS = "reference_cell query_cell score\n"
            + "r1 1 1\nr2 01 1\nr3 t 1\nr6 01 0\nr5 x 0.5\nr4 01 1\n";
    private static final String LABELS = "cell label\nr4 Zulu\nr2 Alpha\nr3 NA\nr1 Alpha\nr5 Zulu\nr6 Alpha\n";
    private static final String VALUES = "cell f1 f2\nr4 12 -2\nr2 8 4\nr3 20 7\nr1 3 5\nr5 1 0\nr6 77 88\n";
    private static final String NEIGHBORS = "cell rank anchor_query distance\n"
            + "01 1 01 0\n01 2 1 2\n01 3 t 7\n1 1 1 0\n1 2 01 2\n1 3 t 5\n"
            + "t 1 t 0\nt 2 1 5\nt 3 01 7\nx 1 x 0\nx 2 t 9\nx 3 1 14\n"
            + "s 1 t 2\ns 2 1 3\ns 3 01 5\n";
    private static final List<String> FILES = List.of("predictions", "scores", "weights", "anchors", "neighbors", "values");

    private String file(String text) throws IOException {
        return Files.writeString(Files.createTempFile(dir, "input ", ".tsv"), text.replace(' ', '\t')).toString();
    }

    private Path invoke(int expected, String query, String anchors, String labels, String... options) throws IOException {
        Path output = dir.resolve("result " + (++sequence));
        execute(expected, output, query, anchors, labels, options);
        return output;
    }

    private void execute(int expected, Path output, String query, String anchors, String labels, String... options)
            throws IOException {
        boolean existing = Files.exists(output);
        var args = new ArrayList<>(List.of("seurat-groups", "transfer", "--query", file(query),
                "--anchors", file(anchors), "--labels", file(labels), "--k-weight", "3", "--no-config", "--no-log", "--out", output.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, JLinAlgCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        if (expected == 0) {
            assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":0"));
            return;
        }
        String code = expected == 3 ? "SKIP3" : "FAIL2";
        assertTrue(log.toString(UTF_8).contains(code), log::toString);
        if (existing) return;
        for (String name : FILES) assertFalse(Files.exists(output.resolve(name + ".tsv")), name);
        if (expected == 3) {
            String warning = Files.readString(output.resolve("WARNINGS.md"));
            assertTrue(warning.contains("SKIP3") && warning.contains("Restore"), warning);
        }
    }

    private static List<String[]> read(Path out, String name, String header) throws IOException {
        var lines = Files.readAllLines(out.resolve(name + ".tsv"));
        assertEquals(header.replace(' ', '\t'), lines.get(0));
        return lines.stream().skip(1).map(line -> line.split("\t", -1)).toList();
    }

    private static Map<String, Map<Integer, Double>> weights(Path out) throws IOException {
        Map<String, Map<Integer, Double>> result = new LinkedHashMap<>();
        for (String[] row : read(out, "weights", "cell anchor weight")) {
            double w = Double.parseDouble(row[2]);
            assertTrue(w > 0 && w <= 1);
            var column = result.computeIfAbsent(row[0], k -> new LinkedHashMap<>());
            assertNull(column.put(Integer.parseInt(row[1]), w));
        }
        for (var column : result.values())
            assertEquals(1, column.values().stream().mapToDouble(Double::doubleValue).sum(), 1e-14);
        return result;
    }

    @Test void zeroScoreConsumesAnExpandedSlotAndWeightsUseOriginalAnchorRows() throws IOException {
        Path out = invoke(0, QUERY, ANCHORS, LABELS);
        var anchors = read(out, "anchors", "reference_cell query_cell score");
        assertEquals(List.of("r1", "r2", "r3", "r6", "r5", "r4"), anchors.stream().map(r -> r[0]).toList());
        assertEquals(0.0, Double.parseDouble(anchors.get(3)[2]));
        var w = weights(out);
        assertEquals(List.of("01", "1", "t", "x", "s"), List.copyOf(w.keySet()));
        assertEquals(Map.of(2, 0.5, 6, 0.5), w.get("01"));
        assertEquals(List.of(1, 2), List.copyOf(w.get("1").keySet()));
        double self = 1 - Math.exp(-1.0 / 4);
        double near = 1 - Math.exp(-(1 - 2.0 / 5) / 4);
        assertEquals(self / (self + near), w.get("1").get(1), 1e-14);
        assertEquals(List.of(3, 5), List.copyOf(w.get("x").keySet()));
        assertFalse(Files.exists(out.resolve("values.tsv")));
    }

    @Test void tiedClassUsesLabelOrderAndMissingLabelsKeepTheirMassAndFeatures() throws IOException {
        Path out = invoke(0, QUERY, ANCHORS, LABELS, "--values", file(VALUES));
        var p = read(out, "predictions", "cell predicted_label max_score missing_weight");
        assertEquals(List.of("01", "1", "t", "x", "s"), p.stream().map(r -> r[0]).toList());
        assertEquals("Zulu", p.get(0)[1]);
        assertEquals(0.5, Double.parseDouble(p.get(0)[2]), 1e-14);
        assertEquals(1.0, Double.parseDouble(p.get(1)[2]), 1e-14);
        var scores = read(out, "scores", "cell label score");
        assertEquals(10, scores.size());
        var tie = scores.stream().filter(r -> r[0].equals("01")).toList();
        assertEquals(List.of("Zulu", "Alpha"), tie.stream().map(r -> r[1]).toList());
        for (var row : tie) assertEquals(0.5, Double.parseDouble(row[2]), 1e-14);
        // At t, the strongest anchor has an unavailable label. Only r1 votes for Alpha.
        double unlabelled = 1 - Math.exp(-0.25);
        double alpha = 1 - Math.exp(-(1 - 5.0 / 7) / 4);
        double fraction = alpha / (unlabelled + alpha);
        assertEquals("Alpha", p.get(2)[1]);
        assertEquals(fraction, Double.parseDouble(p.get(2)[2]), 1e-14);
        assertEquals(1 - fraction, Double.parseDouble(p.get(2)[3]), 1e-14);
        var values = read(out, "values", "cell f1 f2");
        assertEquals("01", values.get(0)[0]);
        assertEquals(10, Double.parseDouble(values.get(0)[1]), 1e-14);
        assertEquals(1, Double.parseDouble(values.get(0)[2]), 1e-14);
        assertEquals("t", values.get(2)[0]);
        assertEquals(20 * (1 - fraction) + 3 * fraction, Double.parseDouble(values.get(2)[1]), 1e-13);
    }

    @Test void suppliedRanksMatchExactSearchAndRespectSdAndAnchorScore() throws IOException {
        Path exact = invoke(0, QUERY, ANCHORS, LABELS, "--sd-weight", "2", "--values", file(VALUES));
        Path replay = invoke(0, QUERY, ANCHORS, LABELS, "--sd-weight", "2", "--values", file(VALUES),
                "--neighbors", file(NEIGHBORS));
        for (String name : FILES)
            assertEquals(-1, Files.mismatch(exact.resolve(name + ".tsv"), replay.resolve(name + ".tsv")), name);
        var rows = read(exact, "neighbors", "cell rank anchor_query distance");
        assertEquals(15, rows.size());
        assertEquals("s", rows.get(12)[0]);
        assertEquals("t", rows.get(12)[2]);
        double own = 1 - Math.exp(-0.5);
        double other = 1 - Math.exp(-(1 - 9.0 / 14));
        assertEquals(own / (own + other), weights(replay).get("x").get(5), 1e-14);
    }

    @Test void duplicateUnknownAndInvalidAnchorRecordsFail() throws IOException {
        for (String bad : List.of(ANCHORS + "r1 1 0.1\n", ANCHORS.replace("r2 01", "other 01"),
                ANCHORS.replace("r3 t", "r3 other"), ANCHORS.replace("0.5", "NaN"),
                ANCHORS.replace("0.5", "-0.01"), ANCHORS.replace("0.5", "1.01")))
            invoke(2, QUERY, bad, LABELS);
    }

    @Test void oneCellWithZeroTotalAnchorWeightRejectsTheBatch() throws IOException {
        String zeros = ANCHORS.replace("r2 01 1", "r2 01 0").replace("r4 01 1", "r4 01 0");
        invoke(2, QUERY, zeros, LABELS);
    }

    @Test void inconsistentCoordinatesAndReferenceFeaturesFail() throws IOException {
        invoke(2, QUERY.replace("s 5", "t 5"), ANCHORS, LABELS);
        invoke(2, QUERY.replace("x 16", "x NaN"), ANCHORS, LABELS);
        invoke(2, QUERY, ANCHORS, LABELS + "r1 Zulu\n");
        invoke(2, QUERY, ANCHORS, LABELS, "--values", file(VALUES.replace("r4 12 -2\nr2 8 4", "r2 8 4\nr4 12 -2")));
        invoke(2, QUERY, ANCHORS, LABELS, "--values", file(VALUES.replace("r1 3", "r1 Infinity")));
        invoke(2, QUERY, ANCHORS, LABELS, "--sd-weight", "0");
    }

    @Test void malformedRanksDoNotFallBackToSearch() throws IOException {
        for (String bad : List.of(NEIGHBORS.replace("s 2 1", "s 2 s"), NEIGHBORS.replace("s 2 1", "s 2 t"),
                NEIGHBORS.replace("s 2 1 3", "s 2 1 -1"), NEIGHBORS.replace("s 2 1 3", "s 2 1 9"),
                NEIGHBORS.replace("s 2 1", "s 3 1"), NEIGHBORS.replace("s 3 01 5\n", ""),
                NEIGHBORS.replace("01 1 01", "1 1 01")))
            invoke(2, QUERY, ANCHORS, LABELS, "--neighbors", file(bad));
    }

    @ParameterizedTest
    @ValueSource(strings = {"--values", "--neighbors"})
    void explicitlyRequestedMissingInputsSkip(String option) throws IOException {
        invoke(3, QUERY, ANCHORS, LABELS, option, dir.resolve("absent.tsv").toString());
    }

    @Test void existingOutputRemainsIntact() throws IOException {
        Path out = invoke(0, QUERY, ANCHORS, LABELS);
        byte[] predictions = Files.readAllBytes(out.resolve("predictions.tsv"));
        execute(2, out, QUERY, ANCHORS, LABELS, "--sd-weight", "2");
        assertArrayEquals(predictions, Files.readAllBytes(out.resolve("predictions.tsv")));
    }

    @Test void helpDescribesTransferInputs() {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(0, SeuratGroupsCli.run(new String[]{"transfer", "--help"}, stream, stream));
        }
        for (String text : List.of("transfer", "--anchors", "--labels", "--query", "--k-weight"))
            assertTrue(log.toString(UTF_8).contains(text), text);
    }
}
