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

class ScikitAllelCliTest {
    @TempDir Path tmp;

    int run(String... options) {
        var args = new ArrayList<>(List.of("convert-original", "--out", tmp.resolve("result").toString()));
        args.addAll(List.of(options));
        try (var sink = new PrintStream(new ByteArrayOutputStream())) {
            return ScikitAllelCli.run(args.toArray(String[]::new), sink, sink);
        }
    }

    @Test void publicHelpAndPackagedWorker() throws Exception {
        var text = new ByteArrayOutputStream();
        try (var sink = new PrintStream(text); var worker = ScikitAllelCli.class.getResourceAsStream(ScikitAllelCli.WORKER)) {
            assertEquals(0, ScikitAllelCli.run(new String[]{"convert-original","--help"}, sink, sink));
            assertTrue(text.toString().contains("--types"));
            assertTrue(text.toString().contains("--buffer-size"));
            assertNotNull(worker);
            assertTrue(worker.readAllBytes().length > 0);
        }
    }

    @Test void missingVcfIsActionableSkip() throws Exception {
        assertEquals(3, run("--vcf", tmp.resolve("missing.vcf").toString()));
        assertTrue(Files.readString(tmp.resolve("result/WARNINGS.md")).contains("--vcf"));
        assertFalse(Files.exists(tmp.resolve("result/genotypes.h5")));
    }

    @Test void missingSamplesAreNotIgnored() throws Exception {
        var vcf = Files.createFile(tmp.resolve("input.vcf"));
        assertEquals(3, run("--vcf", vcf.toString(), "--samples", tmp.resolve("unknown.tsv").toString()));
        assertTrue(Files.readString(tmp.resolve("result/WARNINGS.md")).contains("--samples"));
    }

    @Test void missingInterpreterIsActionableSkip() throws Exception {
        var input = Files.createFile(tmp.resolve("input.vcf"));
        assertEquals(3, run("--vcf", input.toString(), "--python", tmp.resolve("nonexistent-python").toString()));
        assertTrue(Files.readString(tmp.resolve("result/WARNINGS.md")).contains("--python"));
        assertFalse(Files.exists(tmp.resolve("result/convert-worker.py")));
    }

    @Test void mismatchedEditionFails() throws Exception {
        assertEquals(2, run("--runtime-version", "1.3.7"));
        assertTrue(Files.readString(tmp.resolve("result/WARNINGS.md")).contains("1.2.1"));
    }

    @Test void invalidBufferSizeFailsBeforeInvokingPython() throws Exception {
        assertEquals(2, run("--buffer-size", "0"));
        assertFalse(Files.exists(tmp.resolve("result/genotypes.h5")));
        assertTrue(Files.readString(tmp.resolve("result/WARNINGS.md")).contains("buffer-size"));
    }
}
