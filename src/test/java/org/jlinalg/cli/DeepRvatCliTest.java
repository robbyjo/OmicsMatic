/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class DeepRvatCliTest {
    @TempDir Path dir;

    private int run(String... args) {
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return DeepRvatCli.run(args, stream, stream);
        }
    }

    @Test void recordsMissingInputWithActionAndSkipsAnalysis() throws IOException {
        Path dest = dir.resolve("out");
        assertEquals(3, run("score", "--genotypes", dir.resolve("absent.h5").toString(), "--out", dest.toString()));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).startsWith("SKIP3. Restore"));
        assertTrue(Files.readString(dest.resolve("manifest.yaml")).contains("skipped"));
        assertFalse(Files.exists(dest.resolve("results")));
    }

    @Test void recordsMissingRuntimeWithRecoveryInstructions() throws IOException {
        Path file = Files.writeString(dir.resolve("example"), "runtime probe\n");
        Path dest = dir.resolve("out");
        assertEquals(3, run("score", "--genotypes", file.toString(), "--variants", file.toString(),
                "--annotations", file.toString(), "--genes", file.toString(),
                "--python", dir.resolve("missing-runtime").toString(), "--out", dest.toString()));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("DEEPRVAT_PYTHON"));
        assertFalse(Files.exists(dest.resolve("results")));
    }

    @Test void invalidThresholdFailsAndRetryPreservesExistingResult() throws IOException {
        Path dest = dir.resolve("out");
        assertEquals(2, run("score", "--max-maf", "NaN", "--out", dest.toString()));
        String original = Files.readString(dest.resolve("WARNINGS.md"));
        assertTrue(original.startsWith("FAIL2."));
        assertEquals(2, run("score", "--genotypes", "new-input", "--out", dest.toString()));
        assertEquals(original, Files.readString(dest.resolve("WARNINGS.md")));
    }

    private void array(String name, String shape, byte[] payload) throws IOException {
        String description = "{'descr': '<f4', 'fortran_order': False, 'shape': " + shape + ", }";
        int padding = Math.floorMod(-11 - description.length(), 64);
        byte[] header = (description + " ".repeat(padding) + "\n").getBytes(StandardCharsets.US_ASCII);
        var data = ByteBuffer.allocate(10 + header.length + payload.length).order(ByteOrder.LITTLE_ENDIAN);
        data.put((byte) 0x93).put("NUMPY".getBytes(StandardCharsets.US_ASCII)).put((byte) 1)
                .put((byte) 0).putShort((short) header.length).put(header).put(payload);
        Files.write(dir.resolve(name), data.array());
    }

    private Map<String,Object> report(boolean exported) throws IOException {
        array("burdens.npy", "(2, 1, 30)", new byte[240]);
        array("mean-burden.npy", "(2, 1)", new byte[8]);
        Files.writeString(dir.resolve("samples.tsv"), "sample_id\nS2\nS1\n");
        Files.writeString(dir.resolve("genes.tsv"), "gene_id\nG1\n");
        var repeats = new ArrayList<String>();
        repeats.add("repeat");
        for (int i = 0; i < 30; i++) repeats.add("repeat_" + i);
        Files.write(dir.resolve("repeats.tsv"), repeats);
        var hashes = new LinkedHashMap<String,String>();
        for (String file : List.of("burdens.npy", "mean-burden.npy", "samples.tsv", "genes.tsv", "repeats.tsv"))
            hashes.put(file, FollowupSupport.hash(dir.resolve(file)));
        var report = new LinkedHashMap<String,Object>();
        report.put("status", "completed-with-warnings");
        report.put("warnings", List.of("check annotation provenance"));
        report.put("sample_count", 2);
        report.put("gene_count", 1);
        report.put("repeat_count", 30);
        report.put("outputs_sha256", hashes);
        if (exported) {
            Path bundle = Files.createDirectory(dir.resolve("native-inputs"));
            var nativeHashes = new LinkedHashMap<String,String>();
            for (String key : List.of("samples.tsv", "genes.tsv")) {
                Path axis = Files.copy(dir.resolve(key), bundle.resolve(key));
                nativeHashes.put(key, FollowupSupport.hash(axis));
            }
            Path batch = Files.write(bundle.resolve("batch-00000.npy"), new byte[] {0, 1, 2});
            nativeHashes.put("batch-00000.npy", FollowupSupport.hash(batch));
            var nested = Map.of("schema_version", 1, "annotation_names", DeepRvatNativeModel.ANNOTATIONS,
                    "samples_sha256", nativeHashes.get("samples.tsv"), "genes_sha256", nativeHashes.get("genes.tsv"),
                    "batches", List.of(Map.of("file", "batch-00000.npy", "sha256", nativeHashes.get("batch-00000.npy"))));
            Path nestedReport = Files.writeString(bundle.resolve("manifest.json"), RegenieRuntime.json(nested));
            nativeHashes.put("manifest.json", FollowupSupport.hash(nestedReport));
            report.put("native_input_sha256", nativeHashes);
        }
        Files.writeString(dir.resolve("run.json"), RegenieRuntime.json(report));
        return report;
    }

    @Test void verifiesArraysAxesAndSourceWarnings() throws IOException {
        var completed = report(false);
        var warnings = new ArrayList<String>();
        var manifest = new HashMap<String,Object>();
        DeepRvatCli.verifyResults(dir, false, false, manifest, warnings);
        assertEquals(List.of("WARNING. check annotation provenance"), warnings);
        assertEquals(2L, manifest.get("sample_count"));
        completed.put("sample_count", 1);
        Files.writeString(dir.resolve("run.json"), RegenieRuntime.json(completed));
        assertTrue(assertThrows(IOException.class,
                () -> DeepRvatCli.verifyResults(dir, false, false, manifest, warnings)).getMessage().contains("shape"));
    }

    @Test void preparesCheckedInputsWithoutPublishingInferredScores() throws IOException {
        var completed = report(true);
        completed.put("outputs_sha256", Map.of());
        for (String file : List.of("burdens.npy", "mean-burden.npy", "samples.tsv", "genes.tsv", "repeats.tsv"))
            Files.delete(dir.resolve(file));
        Files.writeString(dir.resolve("run.json"), RegenieRuntime.json(completed));
        DeepRvatCli.verifyResults(dir, true, true, new HashMap<>(), new ArrayList<>());
        array("mean-burden.npy", "(2, 1)", new byte[8]);
        assertThrows(IOException.class, () -> DeepRvatCli.verifyResults(dir, true, true, new HashMap<>(), new ArrayList<>()));
    }

    @Test void rejectsChangedAxisAndTruncatedNativeExports() throws IOException {
        report(true);
        var manifest = new HashMap<String,Object>();
        var warnings = new ArrayList<String>();
        DeepRvatCli.verifyResults(dir, true, false, manifest, warnings);
        Files.writeString(dir.resolve("native-inputs/manifest.json"), "");
        assertTrue(assertThrows(IOException.class,
                () -> DeepRvatCli.verifyResults(dir, true, false, manifest, warnings)).getMessage().contains("manifest.json"));
        Files.writeString(dir.resolve("genes.tsv"), "gene_id\nG2\n");
        assertTrue(assertThrows(IOException.class,
                () -> DeepRvatCli.verifyResults(dir, true, false, manifest, warnings)).getMessage().contains("genes.tsv"));
    }
}
