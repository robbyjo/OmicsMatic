/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MegaHitNativeTest {
    @TempDir Path dir;
    private final PrintStream quiet = new PrintStream(OutputStream.nullOutputStream());

    private Path file(String name, String data) throws Exception {
        Path file = dir.resolve(name);
        Files.writeString(file, data, StandardCharsets.ISO_8859_1);
        return file;
    }

    private int run(String operation, String dest, String... options) {
        var args = new ArrayList<>(List.of(operation, "--out", dir.resolve(dest).toString()));
        args.addAll(List.of(options));
        return MegaHitNative.run(args.toArray(String[]::new), quiet, quiet);
    }

    @Test void releaseSpecificMeanAndN50HalfBoundary() throws Exception {
        file("in.fa", ">x one\nAAAAA\n>y two\nTTT\n>z three\nGG\n>short short\nC\n");
        Path list = file("in.list", "in.fa\n");
        for (String release : List.of("1.1.4", "1.2.9")) {
            assertEquals(0, run("filter-contigs", release, "--release", release, "--min-contig-len", "2", "--inputs", list.toString()));
            assertEquals("3\t10\t2\t5\t3\t5", Files.readAllLines(dir.resolve(release + "/contig-stats.tsv")).get(1));
            assertFalse(Files.readString(dir.resolve(release + "/final.contigs.fa")).contains("short"));
        }
        file("in.fa", ">a one\nAAAA\n>b two\nGGG\n");
        for (String release : List.of("1.1.4", "1.2.9")) {
            assertEquals(0, run("filter-contigs", release + "mean", "--release", release, "--min-contig-len", "0", "--inputs", list.toString()));
            int mean = release.equals("1.1.4") ? 4 : 3;
            assertTrue(Files.readString(dir.resolve(release + "mean/contig-stats.txt")).contains("avg " + mean + " bp"));
        }
    }

    @Test void absentCommentPreservesHistoricalBufferAcrossOrderedFiles() throws Exception {
        file("a.fa", ">a\nA\n>b important\nC\n");
        file("b.fa", ">c\nT\n>d  two spaces\nG\n");
        Path list = file("list", "a.fa\nb.fa\n");
        assertEquals(0, run("filter-contigs", "out", "--inputs", list.toString(), "--min-contig-len", "1"));
        assertEquals(">a (null)\nA\n>b important\nC\n>c important\nT\n>d  two spaces\nG\n", Files.readString(dir.resolve("out/final.contigs.fa")));
        assertTrue(Files.isRegularFile(dir.resolve("out/WARNINGS.md")));
    }

    @Test void wrappedFastqMagicGzipAndTruncatedQualityExposeCompletePrefix() throws Exception {
        Path gz = dir.resolve("reads.data");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(gz))) {
            stream.write(("@a one\r\nAC\r\nGT\r\n+abc\r\n!!\r\n!!\r\n@b two\nCG\n+\nII\n@bad incomplete\nAAA\n+\nI\n")
                    .getBytes(StandardCharsets.ISO_8859_1));
        }
        Path list = file("files", "reads.data\n");
        assertEquals(0, run("read-stat", "out", "--inputs", list.toString()));
        assertEquals("number reads: 2\ntotal size: 6\nlongest: 4\nshortest: 2\navg: 3.000000\n",
                Files.readString(dir.resolve("out/read-stat.txt")));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("complete prefix"));
    }

    @Test void mergeUsesLexicalStageOrderBeforeFinalIteration() throws Exception {
        Path inter = Files.createDirectory(dir.resolve("inter"));
        Files.writeString(inter.resolve("k99.final.contigs.fa"), ">third k99\nGGG\n");
        Files.writeString(inter.resolve("k127.final.contigs.fa"), ">first k127\nAAA\n");
        Files.writeString(inter.resolve("k21.final.contigs.fa"), ">second k21\nTTT\n");
        Files.writeString(inter.resolve("k127.contigs.fa"), ">last k127\nCCCC\n");
        Files.writeString(inter.resolve("k21.contigs.fa"), ">ignored old graph\nA\n");
        assertEquals(0, run("finalize", "out", "--intermediates", inter.toString(), "--final-k", "127", "--min-contig-len", "1"));
        assertEquals(">first k127\nAAA\n>second k21\nTTT\n>third k99\nGGG\n>last k127\nCCCC\n",
                Files.readString(dir.resolve("out/final.contigs.fa")));
        assertEquals(3, run("finalize", "incomplete", "--intermediates", inter.toString(), "--final-k", "71"));
        assertFalse(Files.exists(dir.resolve("incomplete/final.contigs.fa")));
    }

    @Test void zeroReadsCarryTheirHistoricalSentinelAndUndefinedMean() throws Exception {
        file("empty", "");
        Path list = file("list", "empty\n");
        assertEquals(0, run("read-stat", "zero", "--inputs", list.toString()));
        assertTrue(Files.readString(dir.resolve("zero/read-stat.txt")).endsWith("shortest: 999999999\navg: -nan\n"));
        assertTrue(Files.readString(dir.resolve("zero/analysis-status.json")).contains("completed-with-warnings"));
    }

    @Test void missingAndInvalidRequestsPublishWarningsAndNoDataProduct() throws Exception {
        Path missing = file("missing-list", "does-not-exist.fa\n");
        assertEquals(3, run("filter-contigs", "skip", "--inputs", missing.toString()));
        assertFalse(Files.exists(dir.resolve("skip/final.contigs.fa")));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("Restore"));
        assertEquals(2, run("filter-contigs", "invalid", "--release", "other", "--inputs", missing.toString()));
        assertFalse(Files.exists(dir.resolve("invalid/contig-stats.txt")));
    }
}
