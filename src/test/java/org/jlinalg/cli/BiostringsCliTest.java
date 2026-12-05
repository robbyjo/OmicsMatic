/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.concurrent.Callable;
import java.util.concurrent.Executors;
import org.jlinalg.sequence.BiostringsExonGc;
import org.jlinalg.sequence.FastaIndexes;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BiostringsCliTest {
    @TempDir Path dir;

    private Path input(String name, String data) throws Exception {
        return Files.writeString(dir.resolve(name), data);
    }

    private Path reference(String data) throws Exception {
        Path fasta = input("ref.fa", data);
        FastaIndexes.build(fasta).write(Path.of(fasta + ".fai"));
        return fasta;
    }

    private int count(Path fasta, Path ranges, Path output, ByteArrayOutputStream messages) {
        try (var log = new PrintStream(messages)) {
            return BiostringsCli.run(new String[]{"exon-gc", "--fasta", fasta.toString(),
                "--ranges", ranges.toString(), "--out", output.toString()}, log, log);
        }
    }

    @Test void closedBoundsIupacGroupsDuplicateAndEmptyRangesArePreserved() throws Exception {
        Path dna = reference(">chr1  AC:example\r\ntccgRnA-\r\n.+nYtaCG\r\n>chrY\r\nNRY\r\n");
        Path ranges = input("regions.tsv", BiostringsExonGc.RANGES + "\nchr1\t2\t8\nchrY\t1\t3\n"
            + "chr1\t10\t9\nchr1\t2\t8\nchr1\t16\t16\n");
        Path result = dir.resolve("result.tsv");
        assertEquals(0, count(dna, ranges, result, new ByteArrayOutputStream()));
        String first = "chr1\t2\t8\t6\t7\t1\t0\t1\t2\t3\t4\t0.75\t0.75\n";
        assertEquals(BiostringsExonGc.OUTPUT + "\n" + first
            + "chrY\t1\t3\t2\t3\t0\t0\t0\t0\t0\t0\tNaN\tNaN\n"
            + "chr1\t10\t9\t-1\t0\t0\t0\t0\t0\t0\t0\tNaN\tNaN\n" + first
            + "chr1\t16\t16\t0\t1\t0\t0\t1\t0\t1\t1\t1.0\t1.0\n", Files.readString(result));
    }

    @Test void matchesRHalfwayRoundingInBothDirectionsAndCrossesReaderChunk() throws Exception {
        Path fasta = reference(">one\nGAAAAAAA\n>three\nCGGAAAAA\n>many\n" + "N".repeat(65536) + "g\n");
        Path ranges = input("regions.tsv", BiostringsExonGc.RANGES + "\none\t1\t8\nthree\t1\t8\nmany\t1\t65537\n");
        Path output = dir.resolve("gc.tsv");
        assertEquals(0, count(fasta, ranges, output, new ByteArrayOutputStream()));
        var lines = Files.readAllLines(output);
        assertTrue(lines.get(1).endsWith("\t0.125\t0.12"));
        assertTrue(lines.get(2).endsWith("\t0.375\t0.38"));
        assertTrue(lines.get(3).endsWith("\t1\t1\t1.0\t1.0"));
    }

    @Test void printsTheOriginalDoubleForOrdinaryRTableReaders() throws Exception {
        Path fasta = reference(">chr1\n" + "C".repeat(35) + "T".repeat(92) + "\n");
        Path ranges = input("regions.tsv", BiostringsExonGc.RANGES + "\nchr1\t1\t127\n");
        Path output = dir.resolve("gc.tsv");
        assertEquals(0, count(fasta, ranges, output, new ByteArrayOutputStream()));
        assertTrue(Files.readAllLines(output).get(1).endsWith("\t0.27559055118110237\t0.28"));
    }

    @Test void distinguishesMissingIndexFromInvalidOrOutOfBoundsRowsAndDoesNotLeavePartialResults() throws Exception {
        Path fasta = reference(">chr1\nAAAACC\n");
        Path idx = Path.of(fasta + ".fai");
        Path ranges = input("ranges.tsv", BiostringsExonGc.RANGES + "\nchr1\t1\t2\nchr1\t5\t7\n");
        Path target = dir.resolve("gc.tsv");
        var log = new ByteArrayOutputStream();
        assertEquals(2, count(fasta, ranges, target, log));
        assertTrue(log.toString().contains("line 3"));
        assertFalse(Files.exists(target));
        Files.writeString(idx, Files.readString(idx).replace("chr1\t6", "chr1\t5"));
        assertEquals(2, count(fasta, ranges, target, log));
        Files.delete(idx);
        assertEquals(3, count(fasta, ranges, target, log));
        assertTrue(log.toString().contains("SKIP3"));
        try (var files = Files.list(dir)) {
            assertFalse(files.anyMatch(p -> p.getFileName().toString().startsWith(".biostrings-")));
        }
    }

    @Test void twoWritersCannotReplaceEachOthersResults() throws Exception {
        Path fasta = reference(">chr1\nACGT\n");
        Path ranges = input("ranges.tsv", "chrom\tstart\tend\nchr1\t1\t4\n");
        Path target = dir.resolve("summary.tsv");
        Callable<Integer> run = () -> count(fasta, ranges, target, new ByteArrayOutputStream());
        var pool = Executors.newFixedThreadPool(2);
        try {
            var completions = pool.invokeAll(java.util.List.of(run, run));
            assertEquals(2, completions.get(0).get() + completions.get(1).get());
            assertEquals(2, Files.readAllLines(target).size());
        } finally {
            pool.shutdownNow();
        }
    }

    @Test void helpAndPwmAreAvailableAtTheNormalEntryPoint() throws Exception {
        Path source = input("matrix.tsv", "base\tleft\tright\nA\t1\t2\nC\t3\t4\nG\t5\t6\nT\t7\t8\n");
        Path result = dir.resolve("reverse.tsv");
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(0, JLinAlgCli.run(new String[]{"biostrings","reverse-complement-pwm",
                "--matrix",source.toString(),"--out",result.toString()}, log, log));
            assertEquals(0, BiostringsCli.run(new String[]{"--help"}, log, log));
            assertEquals(2, BiostringsCli.run(new String[]{"other"}, log, log));
        }
        assertEquals("base\tleft\tright\nA\t8\t7\nC\t6\t5\nG\t4\t3\nT\t2\t1\n", Files.readString(result));
        assertTrue(bytes.toString().contains("one-based closed"));
    }
}
