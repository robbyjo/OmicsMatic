/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;

class AbiSdsCliTest {
    @TempDir Path dir;
    private String run(int code, String... args) {
        ByteArrayOutputStream buffer = new ByteArrayOutputStream();
        PrintStream log = new PrintStream(buffer);
        assertEquals(code, AbiSdsCli.run(args, log, log), buffer::toString);
        return buffer.toString();
    }

    @Test void missingPrerequisitesAndMalformedInputsAreDistinct() throws IOException {
        Path out = dir.resolve("empty"), bad = dir.resolve("bad"), input = Files.writeString(dir.resolve("a"), "x\n");
        assertTrue(run(3, "curves", "--eds", input.toString(), "--out", out.toString()).contains("--thresholds"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("skipped"));
        assertTrue(run(2, "results", "--input", input.toString(), "--out", bad.toString()).contains("FAIL2"));
        assertFalse(Files.exists(bad.resolve("wells.tsv")));
        assertTrue(Files.readString(bad.resolve("analysis-status.json")).contains("failed"));
        assertTrue(run(2, "curves", "--eds", input.toString(), "--thresholds", input.toString(),
                "--out", dir.resolve("same").toString()).contains("distinct"));
    }

    @Test void emptyMeasurementsHaveNoResultAndCannotOverwrite() throws IOException {
        Path file = Files.writeString(dir.resolve("cq.tsv"), "sample_id\tACTB\tHPRT1\n");
        Path out = dir.resolve("review");
        String[] args = {"references","--input",file.toString(),"--out",out.toString()};
        assertTrue(run(0, args).contains("NO_RESULT"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("no_result"));
        assertTrue(Files.readString(out.resolve("manifest.yaml")).contains(FollowupSupport.hash(file)));
        assertTrue(run(2, args).contains("FAIL2"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("1.5.1"));
    }

    @Test void optionErrorsAndHelp() {
        assertTrue(run(0, "--help").contains("7500"));
        assertTrue(run(2, "call").contains("FAIL2"));
        assertTrue(run(2, "references", "--eds", "x").contains("FAIL2"));
        assertTrue(run(2, "curves", "--eds", "x", "--eds", "y").contains("FAIL2"));
    }
}
