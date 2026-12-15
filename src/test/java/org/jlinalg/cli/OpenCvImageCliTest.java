/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Assumptions;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class OpenCvImageCliTest {
    @TempDir Path temp;

    private int run(String... args) {
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return OpenCvImageCli.run(args, stream, stream);
        }
    }

    @Test void helpAndUnknownFlagsAreAvailableWithoutOpenCV() {
        assertEquals(0, run("--help"));
        assertEquals(2, run("resize-original", "--second", "other.png"));
        assertEquals(2, run("unrecognized-operation"));
    }

    @Test void absentInterpreterIsAnActionableSkip() throws Exception {
        Path input = temp.resolve("matrix.tsv");
        Files.writeString(input, "1\t3\n");
        Path out = temp.resolve("missing-tool");
        assertEquals(3, run("resize-original", "--input", input.toString(), "--rows", "2", "--cols", "4",
                "--python", temp.resolve("missing-python").toString(), "--out", out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("installed executable"));
        assertFalse(Files.exists(out.resolve("matrix.tsv")));
    }

    @Test void requiredSecondChannelIsCheckedBeforeRunning() throws Exception {
        Path input = temp.resolve("frame.pgm");
        Files.writeString(input, "P2\n1 1\n255\n0\n");
        Path out = temp.resolve("missing-second");
        assertEquals(2, run("overlap-original", "--input", input.toString(), "--out", out.toString()));
        assertFalse(Files.exists(out.resolve("overlap.tsv")));
    }

    @Test void optionalInstalledOpenCVResizesNumericGrid() throws Exception {
        String python = System.getenv("OMICS_TEST_OPENCV_PYTHON");
        Assumptions.assumeTrue(python != null && !python.isBlank(), "Supply an OpenCV test interpreter");
        Path input = temp.resolve("matrix.tsv");
        Files.writeString(input, "1\t3\n");
        Path out = temp.resolve("grid");
        assertEquals(0, run("resize-original", "--input", input.toString(), "--rows", "2", "--cols", "4",
                "--interpolation", "nearest", "--python", python, "--out", out.toString()));
        assertEquals("1.0\t1.0\t3.0\t3.0\n1.0\t1.0\t3.0\t3.0\n", Files.readString(out.resolve("matrix.tsv")));
    }
}
