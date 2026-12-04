/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CommotDirectionCliTest {
    @TempDir Path dir;

    @Test void packagedDispatchExposesDirectionSelectors() {
        var bytes = new ByteArrayOutputStream();
        try (var out = new PrintStream(bytes)) {
            assertEquals(0, JLinAlgCli.run(new String[]{"commot-direction", "--help"}, out, out));
        }
        assertTrue(bytes.toString().contains("--pathway"));
        assertTrue(bytes.toString().contains("--receptor"));
        assertTrue(bytes.toString().contains("--total"));
    }

    private int attempt(Path output, String... selectors) throws Exception {
        Path input = dir.resolve("input.h5ad");
        if (!Files.exists(input)) Files.writeString(input, "runtime-independent fixture");
        var args = new ArrayList<>(List.of("commot-direction", "--input", input.toString(), "--out",
                output.toString(), "--python", dir.resolve("missing-python").toString(), "--no-config"));
        args.addAll(List.of(selectors));
        return JLinAlgCli.run(args.toArray(String[]::new));
    }

    @Test void selectorConflictsAndInvalidKAreReportedBeforeExecution() throws Exception {
        int index = 0;
        for (var selector : List.of(new String[]{}, new String[]{"--total", "--pathway", "P1"},
                new String[]{"--ligand", "L"}, new String[]{"--total", "--k", "0"})) {
            Path output = dir.resolve("bad-" + index++);
            assertEquals(2, attempt(output, selector));
            assertTrue(Files.readString(output.resolve("manifest.yaml")).contains("analysis_status: failed"));
            assertTrue(Files.isRegularFile(output.resolve("WARNINGS.md")));
            assertFalse(Files.exists(output.resolve("commot.log")));
            assertFalse(Files.exists(output.resolve("results")));
        }
        assertEquals(2, attempt(dir.resolve("duplicate"), "--pathway", "P1", "--pathway", "P1"));
    }

    @Test void unavailableRuntimePreservesOrderedPathwaysAndPublishesNoPartialVectors() throws Exception {
        Path output = dir.resolve("many");
        assertEquals(3, attempt(output, "--pathway", "NC Signals", "--pathway", "PDGF", "--k", "4"));
        String manifest = Files.readString(output.resolve("manifest.yaml"));
        assertTrue(manifest.contains("analysis_status: skipped"));
        assertTrue(manifest.contains("k: 4"));
        assertTrue(manifest.indexOf("NC Signals") >= 0 && manifest.indexOf("NC Signals") < manifest.indexOf("PDGF"));
        assertTrue(manifest.contains(FollowupSupport.hash(dir.resolve("input.h5ad"))));
        assertFalse(Files.exists(output.resolve("work")));
        assertFalse(Files.exists(output.resolve("results")));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("--python"));
    }
}
