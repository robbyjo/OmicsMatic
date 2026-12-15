/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ArtmsOriginalTest {
    @TempDir Path temp;

    private int run(String... args) {
        var stream = new PrintStream(new ByteArrayOutputStream());
        return ArtmsCli.run(args, stream, stream);
    }

    @Test void helpListsBothNativeOperationsAndFit() {
        var bytes = new ByteArrayOutputStream();
        var stream = new PrintStream(bytes);
        assertEquals(0, ArtmsCli.run(new String[]{"--help"}, stream, stream));
        for (String operation : List.of("prepare", "spectral-counts", "quantify"))
            assertTrue(bytes.toString().contains("artms " + operation));
    }

    @Test void missingFeatureInputLeavesActionableSkip() throws IOException {
        Path out = temp.resolve("missing");
        assertEquals(3, run("quantify", "--out", out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--evidence"));
        assertFalse(Files.exists(out.resolve("results")));
        assertFalse(Files.exists(out.resolve("work")));
    }

    @Test void missingInterpreterPreservesInputsAndNoPartialFit() throws IOException {
        Path input = Files.writeString(temp.resolve("my evidence.tsv"), "Protein\tIntensity\nP1\t10\n");
        Path out = temp.resolve("runtime missing");
        assertEquals(3, run("quantify", "--evidence", input.toString(), "--keys", input.toString(),
                "--contrasts", input.toString(), "--out", out.toString(), "--rscript", temp.resolve("absent R").toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--rscript"));
        assertEquals("Protein\tIntensity\nP1\t10\n", Files.readString(input));
        assertFalse(Files.exists(temp.resolve("my evidence-mss.txt")));
        assertFalse(Files.exists(out.resolve("results")));
    }

    @Test void invalidLibraryAndTimeoutHaveDistinctStatuses() throws IOException {
        Path input = Files.writeString(temp.resolve("test.txt"), "one\n");
        var args = List.of("quantify", "--evidence", input.toString(), "--keys", input.toString(),
                "--contrasts", input.toString());
        var missing = new ArrayList<>(args);
        missing.addAll(List.of("--r-library", temp.resolve("absent").toString(), "--out", temp.resolve("skip").toString()));
        assertEquals(3, run(missing.toArray(String[]::new)));
        var invalid = new ArrayList<>(args);
        invalid.addAll(List.of("--timeout-seconds", "0", "--out", temp.resolve("invalid").toString()));
        assertEquals(2, run(invalid.toArray(String[]::new)));
        assertTrue(Files.readString(temp.resolve("invalid/WARNINGS.md")).contains("timeout-seconds"));
    }

    @Test void existingDestinationAndUnrecognizedOptionAreRejected() throws IOException {
        Path keep = Files.writeString(temp.resolve("keep"), "preserve");
        assertEquals(2, run("quantify", "--out", temp.toString()));
        assertEquals(2, run("quantify", "--unknown", "value", "--out", temp.resolve("new").toString()));
        assertEquals("preserve", Files.readString(keep));
        assertFalse(Files.exists(temp.resolve("new")));
    }

    @Test void incompleteAndWrongEditionResultsAreRejected() throws IOException {
        Path result = Files.createDirectory(temp.resolve("results"));
        Files.writeString(result.resolve("runtime.json"),
                "{\"artMS\":\"1.18.0\",\"MSstats\":\"4.8.7\",\"sha256\":{}}");
        assertThrows(IOException.class, () -> ArtmsOriginal.verify(result, new HashMap<>(), new ArrayList<>()));
        Files.writeString(result.resolve("runtime.json"),
                "{\"artMS\":\"1.28.0\",\"MSstats\":\"4.8.7\",\"sha256\":{}}");
        assertThrows(IOException.class, () -> ArtmsOriginal.verify(result, new HashMap<>(), new ArrayList<>()));
    }

    @Test void validOutputsRetainMissingTestsAndDetectEdits() throws IOException {
        Path result = Files.createDirectory(temp.resolve("products"));
        var entries = new ArrayList<String>();
        for (String name : List.of("comparisons.txt", "comparisons_ModelQC.txt", "comparisons_sampleSize.txt",
                "comparisons_experimentPower.txt", "comparisons-mss-sampleQuant.txt", "comparisons-mss-groupQuant.txt",
                "comparisons-mss-FeatureLevelData.txt", "comparisons-mss-ProteinLevelData.txt",
                "msstats-input.tsv", "fit.rds", "settings.yaml")) {
            Path f = Files.writeString(result.resolve(name), "fixture");
            entries.add("\"" + name + "\":\"" + FollowupSupport.hash(f) + "\"");
        }
        String json = "{\"artMS\":\"1.18.0\",\"MSstats\":\"4.8.7\",\"comparisons\":2,"
                + "\"tested\":1,\"warnings\":[],\"sha256\":{" + String.join(",", entries) + "}}";
        Path record = Files.writeString(result.resolve("runtime.json"), json);
        var notes = new ArrayList<String>();
        assertTrue(ArtmsOriginal.verify(result, new HashMap<>(), notes));
        assertTrue(notes.get(0).contains("1 contrast rows"));
        Files.writeString(record, json.replace("\"tested\":1", "\"tested\":0"));
        assertFalse(ArtmsOriginal.verify(result, new HashMap<>(), new ArrayList<>()));
        Files.writeString(result.resolve("comparisons.txt"), "changed");
        assertThrows(IOException.class, () -> ArtmsOriginal.verify(result, new HashMap<>(), new ArrayList<>()));
    }
}
