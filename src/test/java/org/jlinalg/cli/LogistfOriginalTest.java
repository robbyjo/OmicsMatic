/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.nio.file.Files;
import java.nio.file.Path;

import static org.junit.jupiter.api.Assertions.*;

class LogistfOriginalTest {
    @TempDir Path root;

    private String[] args(String... extra) throws Exception {
        Path input = root.resolve("design.tsv");
        Files.writeString(input, "outcome\tx\n0\t1\n1\t2\n1\t3\n0\t4\n");
        var args = new java.util.ArrayList<>(java.util.List.of("--input", input.toString(), "--out", root.resolve("results").toString()));
        args.addAll(java.util.List.of(extra));
        return args.toArray(String[]::new);
    }

    @Test void absentRscriptSkipsCleanly() throws Exception {
        assertEquals(3, LogistfOriginal.run(args("--rscript", root.resolve("absent-Rscript").toString()), System.out, System.err));
        assertFalse(Files.exists(root.resolve("results/coefficients.tsv")));
        assertFalse(Files.exists(root.resolve("results/work")));
        assertTrue(Files.readString(root.resolve("results/WARNINGS.md")).contains("Cannot start Rscript"));
    }

    @Test void historicalEditionRequiresItsOwnOriginal() throws Exception {
        assertEquals(3, LogistfOriginal.run(args("--expected-version", "1.24"), System.out, System.err));
        assertTrue(Files.readString(root.resolve("results/WARNINGS.md")).contains("1.24"));
        assertFalse(Files.exists(root.resolve("results/test.tsv")));
    }

    @Test void inconsistentNumericDesignFailsBeforeLaunchingR() throws Exception {
        assertEquals(2, LogistfOriginal.run(args("--test", "absent", "--rscript", root.resolve("absent-Rscript").toString()),
                System.out, System.err));
        assertFalse(Files.exists(root.resolve("results/test.tsv")));
    }

    @Test void bundledWorkerCanBeRestored() throws Exception {
        try (var stream = LogistfOriginal.class.getResourceAsStream("/org/jlinalg/cli/logistf-original.R")) {
            assertNotNull(stream);
            assertTrue(new String(stream.readAllBytes(), java.nio.charset.StandardCharsets.UTF_8).contains("logistf::logistftest("));
        }
    }
}
