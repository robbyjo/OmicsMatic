/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class SeqMinerTssCliTest {
    @TempDir Path dir;

    @Test void distinguishesMissingReferenceFromWrongRelease() throws Exception {
        Path ref = dir.resolve("ref.bed");
        Path ids = Files.writeString(dir.resolve("ids.txt"), "Sox17\n");
        Path out = dir.resolve("results");
        String[] args = {"--ids", ids.toString(), "--reference", ref.toString(), "--out", out.toString()};
        var messages = new ByteArrayOutputStream();
        var err = new PrintStream(messages);
        assertEquals(3, SeqMinerTssCli.run(args, System.out, err));
        assertTrue(messages.toString().contains("SKIPPED."));
        Files.writeString(ref, "chr1\t12\t12\tNM_1\tSox17\t+\n");
        assertEquals(2, SeqMinerTssCli.run(args, System.out, err));
        assertTrue(messages.toString().contains("checksum"));
        assertFalse(Files.exists(out));
    }
}
