/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RphenographOriginalTest {
    @TempDir Path root;

    private int run(String... args) {
        try (var output = new PrintStream(new ByteArrayOutputStream())) {
            return RphenographOriginal.run(args, output, output);
        }
    }

    @Test void missingRuntimeHasActionableSkip() throws Exception {
        Path input = Files.writeString(root.resolve("input.tsv"), "cell\tx\na\t1\nb\t2\nc\t3\nd\t4\n");
        Path dest = root.resolve("unavailable");
        assertEquals(3, run("cluster-original", "--input", input.toString(), "--out", dest.toString(),
                "--rscript", root.resolve("absent-Rscript").toString(), "--k", "2"));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("--rscript"));
        assertFalse(Files.exists(dest.resolve("membership.tsv")));
    }

    @Test void missingInputAndInvalidKAreDistinct() throws Exception {
        Path input = root.resolve("input.tsv");
        Path skipped = root.resolve("skipped");
        assertEquals(3, run("cluster-original", "--input", input.toString(), "--out", skipped.toString()));
        assertTrue(Files.readString(skipped.resolve("WARNINGS.md")).contains("--input"));
        Files.writeString(input, "cell\tx\na\t3\nb\t2\n");
        Path failure = root.resolve("bad-k");
        assertEquals(2, run("cluster-original", "--input", input.toString(), "--out", failure.toString(), "--k", "0"));
        assertTrue(Files.readString(failure.resolve("WARNINGS.md")).contains("k"));
        assertFalse(Files.exists(failure.resolve("edges.tsv")));
    }

    @Test void libraryAndDriverCanBeLocated() throws Exception {
        assertNotNull(RphenographOriginal.class.getResource("/org/jlinalg/rphenograph/run.R"));
        Path input = Files.writeString(root.resolve("cells.tsv"), "cell\tx\na\t1\nb\t2\nc\t3\n");
        Path dest = root.resolve("library");
        assertEquals(3, run("cluster-original", "--input", input.toString(), "--out", dest.toString(),
                "--r-library", root.resolve("missing-library").toString()));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("--r-library"));
    }
}
