/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import org.jlinalg.sequence.BsgenomeGetSeq;
import org.jlinalg.sequence.FastaIndexes;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BsgenomeCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream error = new ByteArrayOutputStream();
    private static final String HEADER = BsgenomeGetSeq.HEADER + "\n";
    private static final String RESULT = BsgenomeGetSeq.HEADER + "\tsequence\n";

    private Path reference(String contents) throws Exception {
        Path fasta = dir.resolve("reference.fa");
        Files.writeString(fasta, contents);
        FastaIndexes.build(fasta).write(Path.of(fasta + ".fai"));
        return fasta;
    }

    private int command(Path fasta, String rows, Path out) throws Exception {
        Path ranges = dir.resolve("ranges.tsv");
        Files.writeString(ranges, HEADER + rows);
        error.reset();
        try (var stdout = new PrintStream(new ByteArrayOutputStream(), true, StandardCharsets.UTF_8);
             var stderr = new PrintStream(error, true, StandardCharsets.UTF_8)) {
            return BsgenomeCli.run(new String[]{"get-seq", "--fasta", fasta.toString(),
                "--ranges", ranges.toString(), "--out", out.toString()}, stdout, stderr);
        }
    }

    @Test void preservesOrderRepeatedNamesMaskedBasesAndAllIupacComplements() throws Exception {
        var fasta = reference(">chr2 bases\r\nacgtryswk\r\nmbdhvn-+.\r\n>chr1\r\nTAGC\r\n");
        Path out = dir.resolve("out.tsv");
        String rows = "same\tchr1\t4\t4\t-\nsame\tchr2\t1\t18\t-\n\tchr2\t7\t12\t+\n";
        assertEquals(0, command(fasta, rows, out), error.toString(StandardCharsets.UTF_8));
        assertEquals(RESULT + "same\tchr1\t4\t4\t-\tG\nsame\tchr2\t1\t18\t-\t.+-NBDHVKMWSRYACGT\n"
            + "\tchr2\t7\t12\t+\tSWKMBD\n", Files.readString(out));
    }

    @Test void allStarsAndEmptyRangesRetainNamesAndWidth() throws Exception {
        var fasta = reference(">chr1\nacgt\n");
        Path out = dir.resolve("stars.tsv");
        assertEquals(0, command(fasta, "a\tchr1\t1\t0\t*\nb\tchr1\t1\t4\t*\nc\tchr1\t5\t4\t*\n", out));
        assertEquals(RESULT + "a\tchr1\t1\t0\t*\t\nb\tchr1\t1\t4\t*\tACGT\nc\tchr1\t5\t4\t*\t\n", Files.readString(out));
        out = dir.resolve("none.tsv");
        assertEquals(0, command(fasta, "", out));
        assertEquals(RESULT, Files.readString(out));
    }

    @Test void streamsAcrossChunkBoundaryOnEitherStrand() throws Exception {
        String bases = "A".repeat(65536) + "CGGTA";
        var fasta = reference(">chr1\n" + bases + "\n");
        Path out = dir.resolve("large.tsv");
        assertEquals(0, command(fasta, "x\tchr1\t1\t65541\t+\ny\tchr1\t1\t65541\t-\n", out));
        assertEquals(RESULT + "x\tchr1\t1\t65541\t+\t" + bases + "\ny\tchr1\t1\t65541\t-\tTACCG"
            + "T".repeat(65536) + "\n", Files.readString(out));
    }

    @Test void invalidOrMixedStrandUnknownContigsAndBadRangesDoNotPublish() throws Exception {
        var fasta = reference(">chr1\nACGT\n");
        Path out = dir.resolve("bad.tsv");
        for (String line : new String[]{"a\tchr1\t1\t1\t*", "a\tchr1\t1\t1\t.", "a\tchr.*\t1\t1\t+",
            "a\tchr1\t0\t1\t+", "a\tchr1\t1\t5\t+", "a\tchr1\t3\t1\t+", "a\tchr1\tNA\t1\t+"}) {
            assertEquals(2, command(fasta, "good\tchr1\t1\t2\t+\n" + line + "\n", out));
            assertFalse(Files.exists(out));
            assertTrue(error.toString(StandardCharsets.UTF_8).contains("FAIL2"));
        }
    }

    @Test void staleIndexAndInvalidDnaCannotReturnMislabelledSequence() throws Exception {
        var fasta = reference(">chr1\nACGU\n");
        Path out = dir.resolve("result.tsv");
        assertEquals(2, command(fasta, "rna\tchr1\t1\t4\t+\n", out));
        assertFalse(Files.exists(out));
        assertTrue(error.toString(StandardCharsets.UTF_8).contains("Invalid DNAString symbol"));
        Files.writeString(fasta, ">other\nACGT\n");
        assertEquals(2, command(fasta, "wrong\tchr1\t1\t4\t+\n", out));
        assertFalse(Files.exists(out));
        assertTrue(error.toString(StandardCharsets.UTF_8).contains("FASTA index does not match"));
        Files.writeString(out, "keep");
        assertEquals(2, command(fasta, "", out));
        assertEquals("keep", Files.readString(out));
    }
}
