/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SpyrrowCliTest {
    @TempDir Path dir;

    @Test void publishesDirectionalScoresWithInputHashes() throws Exception {
        inputs();
        assertEquals(0, run("fit", "--distance", "2"));
        String scores;
        try (var input = new GZIPInputStream(Files.newInputStream(dir.resolve("fit/scores.tsv.gz")))) {
            scores = new String(input.readAllBytes(), StandardCharsets.UTF_8);
        }
        var rows = scores.lines().toList();
        assertEquals(2, rows.size());
        var header = List.of(rows.get(0).split("\\t"));
        String[] pair = rows.get(1).split("\\t");
        assertEquals("a|b", pair[0]);
        assertEquals(8, Double.parseDouble(pair[header.indexOf("L:R_a2b")]));
        assertEquals(15, Double.parseDouble(pair[header.indexOf("L:R_b2a")]));
        var manifest = Files.readString(dir.resolve("fit/manifest.yaml"));
        for (String name : List.of("expression", "coordinates", "interactions")) {
            assertTrue(manifest.contains(FollowupSupport.hash(dir.resolve(name + ".tsv"))));
        }
        assertEquals(2, run("fit", "--distance", "2"));
        assertTrue(Files.exists(dir.resolve("fit/scores.tsv.gz")));
    }

    @Test void missingPrerequisitesProduceActionableSkipAndNoScores() throws Exception {
        inputs();
        assertEquals(3, run("missing-python", "--python", dir.resolve("absent-executable").toString()));
        assertTrue(Files.readString(dir.resolve("missing-python/WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(dir.resolve("missing-python/scores.tsv.gz")));
        Files.delete(dir.resolve("coordinates.tsv"));
        assertEquals(3, run("missing-coordinates"));
        assertTrue(Files.readString(dir.resolve("missing-coordinates/WARNINGS.md")).contains("--coordinates"));
    }

    @Test void defaultCutoffAndBoundaryAreVisible() throws Exception {
        inputs();
        Files.writeString(dir.resolve("coordinates.tsv"), "cell\tx\ty\nb\t0\t0\na\t0.01\t0\n");
        assertEquals(0, run("default"));
        assertTrue(Files.readString(dir.resolve("default/WARNINGS.md")).contains("0.04"));
        assertEquals(2, run("boundary", "--distance", "0.01"));
        assertFalse(Files.exists(dir.resolve("boundary/scores.tsv.gz")));
    }

    @Test void paperGraphIncludesBoundaryAndSelfPairsAndProtectsOriginalSemantics() throws Exception {
        inputs();
        Files.writeString(dir.resolve("coordinates.tsv"), "cell\tx\ty\nb\t200\t0\na\t0\t0\n");
        assertEquals(0, run("paper", "--graph", "p167"));
        try (var input = new GZIPInputStream(Files.newInputStream(dir.resolve("paper/scores.tsv.gz")))) {
            var keys = new String(input.readAllBytes(), StandardCharsets.UTF_8).lines()
                    .skip(1).map(row -> row.substring(0, row.indexOf('\t'))).toList();
            assertEquals(List.of("a|a", "a|b", "b|b"), keys);
        }
        assertEquals(2, run("unknown", "--graph", "other"));
        assertEquals(2, run("conflict", "--graph", "p167", "--python", "python3"));
        assertTrue(Files.readString(dir.resolve("conflict/WARNINGS.md")).contains("without --python"));
    }

    private void inputs() throws Exception {
        Files.writeString(dir.resolve("expression.tsv"), "cell\tL\tR\na\t4\t9\nb\t25\t16\n");
        Files.writeString(dir.resolve("coordinates.tsv"), "cell\tx\ty\nb\t1\t0\na\t0\t0\n");
        Files.writeString(dir.resolve("interactions.tsv"), "ligand\treceptor\nL\tR\n");
    }

    private int run(String name, String... extra) {
        var args = new ArrayList<>(List.of("spyrrow", "communication", "--no-log", "--no-config",
                "--expression", dir.resolve("expression.tsv").toString(), "--interactions",
                dir.resolve("interactions.tsv").toString(), "--coordinates", dir.resolve("coordinates.tsv").toString(),
                "--out", dir.resolve(name).toString()));
        args.addAll(List.of(extra));
        try (var out = new PrintStream(new ByteArrayOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new), out, out);
        }
    }
}
