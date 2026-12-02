/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class StarDistCliTest {
    @TempDir Path root;
    int run(String profile, String... more) throws IOException {
        Path image = Files.writeString(root.resolve("image"), "fixture");
        var args = new ArrayList<>(List.of("--profile", profile, "--image", image.toString(),
                "--out", root.resolve("out").toString(), "--python", root.resolve("missing-python").toString()));
        args.addAll(List.of(more));
        return StarDistCli.run(args.toArray(String[]::new), System.out, System.err);
    }
    @Test void listsAllProfiles() {
        var log = new ByteArrayOutputStream();
        assertEquals(0, StarDistCli.run(new String[]{"--help"}, new PrintStream(log), System.err));
        for (String name : List.of("lung-he", "lung-gex", "adrenal-he", "volume", "train-volume"))
            assertTrue(log.toString().contains(name));
    }
    @Test void missingInterpreterExplainsHowToInstall() throws Exception {
        assertEquals(3, run("adrenal-he"));
        assertTrue(Files.readString(root.resolve("out/WARNINGS.md")).contains("install.py"));
        assertFalse(Files.exists(root.resolve("out/results")));
    }
    @Test void invalidThresholdFailsBeforeStartingPython() throws Exception {
        assertEquals(2, run("lung-he", "--nms", "1.1"));
        assertTrue(Files.readString(root.resolve("out/WARNINGS.md")).contains("within [0,1]"));
        assertFalse(Files.exists(root.resolve("out/results")));
    }
    @Test void volumeRequiresExplicitModelSelection() throws Exception {
        assertEquals(2, run("volume"));
        assertTrue(Files.readString(root.resolve("out/WARNINGS.md")).contains("custom --model-dir"));
    }
    @Test void trainingOptionsRejectedForImageProfile() throws Exception {
        assertEquals(2, run("lung-gex", "--training-config", "irrelevant"));
        assertFalse(Files.exists(root.resolve("out/results")));
    }
}
