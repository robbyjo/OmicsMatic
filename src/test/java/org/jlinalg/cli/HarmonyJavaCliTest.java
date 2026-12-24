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
import java.util.Collections;
import java.util.List;
import java.util.Random;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class HarmonyJavaCliTest {
    @TempDir Path directory;
    private Path matrix, metadata;
    private static final int CELLS = 90;

    @BeforeEach void fixture() throws IOException {
        matrix = directory.resolve("input.tsv");
        metadata = directory.resolve("meta.tsv");
        var x = new StringBuilder("obs_id\tPC_2\tPC_7\tPC_11\n");
        var meta = new StringBuilder("obs_id\tdonor\tbatch\n");
        var random = new Random(789);
        // Each of three distinct cell groups contains five replicates of
        // every donor and batch combination. Shifts affect separate axes.
        for (int i = 0; i < CELLS; i++) {
            String id = "cell" + i;
            meta.append(id).append("\tD").append(i % 3).append("\tB").append(i % 2).append('\n');
            x.append(id);
            for (int j = 0; j < 3; j++) {
                double offset = j == 0 ? 0.45 * (i % 3 - 1) : j == 1 ? 0.8 * (i % 2 - 0.5) : 0;
                x.append('\t').append((i / 30 == j ? 4 : 0) + offset + 0.12 * random.nextGaussian());
            }
            x.append('\n');
        }
        Files.writeString(matrix, x);
        Files.writeString(metadata, meta);
    }

    private Path run(String name, int expected, String... options) {
        Path out = directory.resolve(name);
        var args = new ArrayList<>(List.of("--method", "harmony", "--engine", "java",
                "--matrix", matrix.toString(), "--metadata", metadata.toString(), "--seed", "42",
                "--iterations", "2", "--clusters", "3", "--out", out.toString()));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            int status = CellEmbeddingCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, status, bytes.toString(StandardCharsets.UTF_8));
        }
        return out;
    }

    private Path twoVariables(String name, String lambda) {
        return run(name, 0, "--batch-columns", "donor,batch", "--theta", "1,2",
                "--lambda", lambda, "--sigma", "0.1");
    }

    private void reject(String name, int code, String... options) throws IOException {
        Path out = run(name, code, options);
        assertTrue(Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+", "")
                .contains("\"exit_code\":" + code));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code == 3 ? "SKIP3" : "FAIL2"));
        try (var paths = Files.walk(out)) {
            assertFalse(paths.anyMatch(p -> p.toString().endsWith(".tsv")), name);
        }
    }

    @Test void alignsByIdAndPreservesAxesAndProbabilities() throws IOException {
        Path first = twoVariables("first", "1,1");
        var meta = Files.readAllLines(metadata);
        Collections.shuffle(meta.subList(1, meta.size()), new Random(77));
        Files.write(metadata, meta);
        Path second = twoVariables("replay", "1,1");
        for (String file : List.of("results.tsv", "memberships.tsv", "objective.tsv"))
            assertEquals(-1L, Files.mismatch(first.resolve(file), second.resolve(file)), file);
        var results = DelimitedData.read(first.resolve("results.tsv"));
        var weights = DelimitedData.read(first.resolve("memberships.tsv"));
        assertEquals(List.of("obs_id", "PC_2", "PC_7", "PC_11"), results.header());
        assertEquals(List.of("obs_id", "cluster1", "cluster2", "cluster3"), weights.header());
        assertEquals(CELLS, results.rows().size());
        assertEquals(CELLS, weights.rows().size());
        for (int i = 0; i < CELLS; i++) {
            String[] row = results.rows().get(i), probabilities = weights.rows().get(i);
            assertEquals("cell" + i, row[0]);
            assertEquals(row[0], probabilities[0]);
            double total = 0;
            for (int j = 1; j <= 3; j++) {
                assertTrue(Double.isFinite(Double.parseDouble(row[j])));
                double value = Double.parseDouble(probabilities[j]);
                assertTrue(value >= 0 && value <= 1);
                total += value;
            }
            assertEquals(1, total, 1e-12);
            assertTrue(Double.parseDouble(row[i / 30 + 1]) > 3, "Cell group signal lost");
        }
        var history = DelimitedData.read(first.resolve("objective.tsv"));
        assertEquals(List.of("iteration", "objective", "kmeans_round"), history.header());
        assertTrue(history.rows().size() >= 2 && history.rows().size() <= 3);
        for (int i = 0; i < history.rows().size(); i++) {
            String[] row = history.rows().get(i);
            assertEquals(Integer.toString(i), row[0]);
            assertTrue(Double.isFinite(Double.parseDouble(row[1])));
            if (i == 0) assertEquals("NA", row[2]);
            else assertTrue(Integer.parseInt(row[2]) >= 0 && Integer.parseInt(row[2]) < 20);
        }
    }

    private double batchDifference(Path table) throws IOException {
        var rows = DelimitedData.read(table).rows();
        double difference = 0;
        for (int i = 0; i < CELLS; i++)
            difference += (i % 2 == 1 ? 1 : -1) * Double.parseDouble(rows.get(i)[2]);
        return Math.abs(2 * difference / CELLS);
    }

    @Test void separateBatchPenaltyControlsCorrection() throws IOException {
        double raw = batchDifference(matrix);
        double donorOnly = batchDifference(run("single", 0, "--batch", "donor").resolve("results.tsv"));
        double corrected = batchDifference(twoVariables("both", "1,1").resolve("results.tsv"));
        double penalized = batchDifference(twoVariables("penalized", "1,10").resolve("results.tsv"));
        assertTrue(raw > 0.6 && donorOnly > 0.8 * raw);
        assertTrue(corrected < 0.25 * raw);
        assertTrue(penalized > corrected + 0.1);
    }

    @Test void rejectsDuplicateOrMismatchedObservationIds() throws IOException {
        String original = Files.readString(metadata);
        Files.writeString(metadata, original.replace("cell89\t", "cell0\t"));
        reject("duplicate", 2, "--batch", "donor");
        Files.writeString(metadata, original.replace("cell89\t", "unmatched\t"));
        reject("unmatched", 2, "--batch", "donor");
        Files.writeString(metadata, original);
        Files.writeString(matrix, Files.readString(matrix).replace("cell89\t", "cell0\t"));
        reject("duplicate-matrix", 2, "--batch", "donor");
    }

    @Test void rejectsInvalidAxesAndUninformativeCovariates() throws IOException {
        String original = Files.readString(matrix);
        Files.writeString(matrix, original.replace("obs_id\t", "other\t"));
        reject("wrong-id", 2, "--batch", "donor");
        Files.writeString(matrix, original.replace("PC_11", "PC_7"));
        reject("duplicate-pc", 2, "--batch", "donor");
        Files.writeString(matrix, original);
        reject("unknown-variable", 2, "--batch", "unknown");
        Files.writeString(metadata, Files.readString(metadata).replace("B1", "B0"));
        reject("single-level", 2, "--batch-columns", "donor,batch");
    }

    @Test void rejectsNonzeroCellWithZeroMaximumAndIdenticalDirections() throws IOException {
        var rows = Files.readAllLines(matrix);
        rows.set(CELLS, "cell89\t-1\t0\t-2");
        Files.write(matrix, rows);
        reject("zero-max", 2, "--batch", "donor");
        for (int i = 0; i < CELLS; i++) rows.set(i + 1, "cell" + i + "\t1\t2\t3");
        Files.write(matrix, rows);
        reject("too-few-directions", 2, "--batch", "donor");
    }

    @Test void missingInputSkipsWithoutTables() throws IOException {
        metadata = directory.resolve("absent.tsv");
        reject("missing", 3, "--batch", "donor");
    }

    @Test void rejectsInvalidPenaltyVectorsAndIncompatibleOptions() {
        run("theta", 2, "--batch-columns", "donor,batch", "--theta", "1,-1");
        run("lambda", 2, "--batch-columns", "donor,batch", "--lambda", "1,0");
        run("length", 2, "--batch-columns", "donor,batch", "--theta", "1,2,3");
        run("sigma", 2, "--batch", "donor", "--sigma", "NaN");
        run("conflict", 2, "--batch", "donor", "--batch-columns", "batch");
        run("python", 2, "--batch", "donor", "--python", "unused");
    }
}
