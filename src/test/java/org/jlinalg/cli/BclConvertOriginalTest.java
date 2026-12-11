/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BclConvertOriginalTest {
    @TempDir Path temp;
    private static final String SINGLE = "@a 1:N:0:A\nAC\n+\n!!\n";
    private static final String LEFT = "A_S1_L001_R1_001.fastq.gz";
    private static final String RIGHT = "A_S1_L001_R2_001.fastq.gz";

    private Path folder(String rows, String list) throws IOException {
        Path root = Files.createDirectory(temp.resolve("fastqs"));
        Path reports = Files.createDirectory(root.resolve("Reports"));
        Files.writeString(reports.resolve("Demultiplex_Stats.csv"), "Lane,SampleID,# Reads\n" + rows);
        Files.writeString(reports.resolve("fastq_list.csv"), "RGSM,Read1File,Read2File\n" + list);
        return root;
    }

    private void gzip(Path target, String content) throws IOException {
        try (var gz = new GZIPOutputStream(Files.newOutputStream(target))) {
            gz.write(content.getBytes(StandardCharsets.US_ASCII));
        }
    }

    @Test void checksPairedRecordsOnceAndRelocatesListedPaths() throws Exception {
        Path root = folder("1,A,1\n1,Undetermined,1\n", "A,fastqs/" + LEFT + ",fastqs/" + RIGHT + "\n");
        gzip(root.resolve(LEFT), SINGLE);
        gzip(root.resolve(RIGHT), SINGLE);
        gzip(root.resolve("Undetermined_S0_L001_R1_001.fastq.gz"), SINGLE);
        gzip(root.resolve("Undetermined_S0_L001_R2_001.fastq.gz"), SINGLE);
        var manifest = new HashMap<String,Object>();
        assertEquals(2, BclConvertOriginal.validateProducts(root, manifest));
        assertEquals(4, manifest.get("template_fastq_files"));
        assertTrue(Files.readString(root.resolve("fastq-list-relative.csv")).contains("A," + LEFT + "," + RIGHT));
        gzip(root.resolve(RIGHT), "");
        assertThrows(IOException.class, () -> BclConvertOriginal.validateProducts(root, manifest));
    }

    @Test void rejectsTruncatedReadsAndLargeCountMismatch() throws Exception {
        Path root = folder("1,A,4751957120\n", "A," + LEFT + ",\n");
        gzip(root.resolve(LEFT), "@a\nAC\n+\n");
        IOException truncated = assertThrows(IOException.class, () -> BclConvertOriginal.validateProducts(root, new HashMap<>()));
        assertTrue(truncated.getMessage().contains("Incomplete FASTQ"));
        gzip(root.resolve(LEFT), SINGLE);
        IOException disagreement = assertThrows(IOException.class, () -> BclConvertOriginal.validateProducts(root, new HashMap<>()));
        assertTrue(disagreement.getMessage().contains("4751957120"));
    }

    @Test void rejectsWrongListedPathAndUnlistedLibrary() throws Exception {
        Path root = folder("1,A,1\n", "A,../elsewhere/" + LEFT + ",\n");
        gzip(root.resolve(LEFT), SINGLE);
        assertThrows(IOException.class, () -> BclConvertOriginal.validateProducts(root, new HashMap<>()));
        Files.writeString(root.resolve("Reports/fastq_list.csv"), "RGSM,Read1File,Read2File\n");
        assertThrows(IOException.class, () -> BclConvertOriginal.validateProducts(root, new HashMap<>()));
    }

    @Test void missingRuntimeWritesActionableSkipWithoutProducts() throws Exception {
        try (var sink = new PrintStream(OutputStream.nullOutputStream())) {
            Path result = temp.resolve("skipped");
            assertEquals(3, BclConvertOriginal.run(new String[]{"--executable", temp.resolve("absent").toString(),
                    "--run-folder", temp.toString(), "--sample-sheet", "empty.csv", "--out", result.toString()}, sink, sink));
            assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("eligible internal Linux host"));
            assertFalse(Files.exists(result.resolve("fastqs")));
        }
    }
}
