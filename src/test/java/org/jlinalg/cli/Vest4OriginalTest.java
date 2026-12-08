/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Vest4OriginalTest {
    @TempDir Path dir;
    private int run(String name, String build, String query) throws IOException {
        Path input=dir.resolve("queries.tsv");
        Files.writeString(input,query);
        try (PrintStream quiet=new PrintStream(OutputStream.nullOutputStream())) {
            return Vest4Original.run(new String[]{"--input",input.toString(),"--build",build,
                    "--runtime-dir",dir.resolve("absent").toString(),"--out",dir.resolve(name).toString()},quiet,quiet);
        }
    }
    @Test void unavailableRuntimeSkipsTheAnalysisWithInstructions() throws IOException {
        assertEquals(3,run("skip","GRCh38","chrom\tpos\tref\talt\n11\t67207624\tA\tG\n"));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("--runtime-dir"));
        assertFalse(Files.exists(dir.resolve("skip/annotations.tsv")));
    }
    @Test void conflictingAssemblyOrMalformedPositionFailsWithoutPublishingScores() throws IOException {
        assertEquals(2,run("wrong","hg19","##reference=GRCh38\nchrom\tpos\tref\talt\n11\t67207624\tA\tG\n"));
        assertEquals(2,run("invalid","hg38","chrom\tpos\tref\talt\n11\t0\tA\tG\n"));
        assertFalse(Files.exists(dir.resolve("wrong/annotations.tsv")));
    }
}
