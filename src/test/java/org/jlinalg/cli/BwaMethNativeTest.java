/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BwaMethNativeTest {
    @TempDir Path tmp;

    private int run(String... args) {
        return BwaMethNative.run(args, System.out, System.err);
    }
    private Path input(String file, String contents) throws IOException {
        Path path = tmp.resolve(file);
        if (file.endsWith(".gz")) {
            try (var out = new GZIPOutputStream(Files.newOutputStream(path))) {
                out.write(contents.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(path, contents);
        return path;
    }
    @Test void writesForwardAndReverseInSourceOrderWithHundredBaseWrapping() throws IOException {
        Path ref = input("ref.fa.gz", ">chr1 region\n" + "c".repeat(72) + "\n" + "g".repeat(29)
                + "\n>chrM\nacgtRYN\n");
        Path out = tmp.resolve("ref");
        assertEquals(0, run("prepare-reference", "--reference", ref.toString(), "--out", out.toString()));
        assertEquals(">rchr1 region\n" + "C".repeat(72) + "A".repeat(28) + "\nA\n>fchr1 region\n"
                + "T".repeat(72) + "G".repeat(28) + "\nG\n>rchrM\nACATRYN\n>fchrM\nATGTRYN\n",
                Files.readString(out.resolve("reference.fa.bwameth.c2t")));
    }
    @Test void unwrappedContigCrossesReaderBlockAndRetainsFinalBaseWithoutNewline() throws IOException {
        String seq = "Cg".repeat(70001);
        Path dir = tmp.resolve("long"), fasta = input("human.fa", ">chr21\n" + seq);
        assertEquals(0,run("prepare-reference","--reference",fasta.toString(),"--out",dir.toString()));
        String[] strands = Files.readString(dir.resolve("reference.fa.bwameth.c2t")).split(">fchr21\n");
        assertEquals("CA".repeat(70001),strands[0].substring(">rchr21\n".length()).replace("\n",""));
        assertEquals("TG".repeat(70001),strands[1].replace("\n",""));
    }
    @Test void invalidOrMissingReferenceProducesDiagnosticsOnly() throws IOException {
        for (String bad : new String[]{"", ">c", ">c\n>next\nG\n", ">c\nT\n>c new\nG\n"}) {
            Path dst = Files.createTempDirectory(tmp, "case").resolve("result");
            assertEquals(2, run("prepare-reference", "--reference", input("bad.fa",bad).toString(), "--out", dst.toString()));
            assertTrue(Files.readString(dst.resolve("WARNINGS.md")).contains("FAIL2"));
            assertFalse(Files.exists(dst.resolve("reference.fa.bwameth.c2t")));
            try (var files=Files.list(dst)) { assertTrue(files.noneMatch(p -> p.getFileName().toString().endsWith(".tmp"))); }
        }
        Path dst = tmp.resolve("missing");
        assertEquals(3,run("prepare-reference","--reference",tmp.resolve("absent").toString(),"--out",dst.toString()));
        assertTrue(Files.readString(dst.resolve("WARNINGS.md")).contains("SKIP3"));
    }
    @Test void separateAndInterleavedLayoutsPreserveBothGenomicSequencesAndQualities() throws IOException {
        String a = "@q_R1 1:N:0:0\nccgn\n+\n!#AA\n", b = "@q_R2 2:N:0:0\ngcyt\n+\n!##B\n";
        String expected = "@q YS:Z:CCGN\tYC:Z:CT\nTTGN\n+\n!#AA\n@q YS:Z:GCYT\tYC:Z:GA\nACYT\n+\n!##B\n";
        Path out=tmp.resolve("paired");
        assertEquals(0,run("convert-reads","--read1",input("r1.fq.gz",a).toString(),"--read2",input("r2.fq",b).toString(),"--out",out.toString()));
        assertEquals(expected,Files.readString(out.resolve("converted.fastq")));
        out=tmp.resolve("interleaved");
        assertEquals(0,run("convert-reads","--read1",input("inter.fq",a+b).toString(),"--interleaved","true","--out",out.toString()));
        assertEquals(expected,Files.readString(out.resolve("converted.fastq")));
    }
    @Test void singleEndConvertsEveryReadCtoTAndReportsShortReads() throws IOException {
        String record="@short/1\nCcG\n+\nABC\n";
        Path out=tmp.resolve("single");
        assertEquals(0,run("convert-reads","--read1",input("r1.fq",record.repeat(51)).toString(),"--out",out.toString()));
        assertEquals("@short YS:Z:CCG\tYC:Z:CT\nTTG\n+\nABC\n".repeat(51),Files.readString(out.resolve("converted.fastq")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("51 reads"));
    }
    @Test void rejectsTruncationWrongMateOrientationAndChangesInPairOrder() throws IOException {
        String a="@read/1\nCG\n+\n!!\n", b="@read/2\nGC\n+\n##\n";
        for (String invalid : new String[]{b.replace("read","other"),a,"",b+b,b.substring(0,b.length()-2)}) {
            Path dir=Files.createTempDirectory(tmp,"bad").resolve("run");
            assertEquals(2,run("convert-reads","--read1",input("first.fq",a).toString(),"--read2",input("second.fq",invalid).toString(),"--out",dir.toString()));
            assertFalse(Files.exists(dir.resolve("converted.fastq")));
        }
    }
}
