/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class HapconOriginalTest {
    @TempDir Path dir;

    @Test void acceptsEachXOnlyTextEncodingAndEmptyDepthRows() throws IOException {
        Path p=dir.resolve("counts.tsv");
        Files.writeString(p,"X\t5000000\t7\t0\t1\t0\nX\t5000001\t0\t0\t0\t1\n");
        assertDoesNotThrow(()->HapconOriginal.validateText(p,"bamtable"));
        Files.writeString(p,"chrX\t5000000\tN\t1\t^.A$\tF\nchrX\t5000030\tN\t0\n");
        assertDoesNotThrow(()->HapconOriginal.validateText(p,"mpileup"));
        Path gz=dir.resolve("counts.gz");
        try(var g=new GZIPOutputStream(Files.newOutputStream(gz))) {g.write(Files.readAllBytes(p));}
        assertDoesNotThrow(()->HapconOriginal.validateText(gz,"mpileup"));
    }

    @Test void detectsSilentCrossChromosomeAndImplicitReferenceBaseErrors() throws IOException {
        Path p=dir.resolve("data");
        Files.writeString(p,"X\t5000001\t2\t0\t3\t0\n2\t5001000\t0\t1\t0\t2\n");
        assertTrue(assertThrows(IOException.class,()->HapconOriginal.validateText(p,"bamtable")).getMessage().contains("X-only"));
        Files.writeString(p,"X\t5000000\tT\t2\t,.\tFF\n");
        assertTrue(assertThrows(IOException.class,()->HapconOriginal.validateText(p,"mpileup")).getMessage().contains("without -f"));
        Files.writeString(p,"X\t7000000\t-1\t0\t0\t1\n");
        assertThrows(IOException.class,()->HapconOriginal.validateText(p,"bamtable"));
    }

    @Test void distinguishesMissingBamIndexFromInvalidArgument() throws IOException {
        Path bam=Files.writeString(dir.resolve("sample.bam"),"read");
        Path ref=Files.writeString(dir.resolve("ref.hdf5"),"data");
        Path meta=Files.writeString(dir.resolve("meta.csv"),"meta");
        try(var ps=new PrintStream(OutputStream.nullOutputStream())) {
            assertEquals(3,HapconOriginal.run(new String[]{"--bam",bam.toString(),"--reference",ref.toString(),"--meta",meta.toString(),"--out",dir.resolve("skip").toString()},ps,ps));
            assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("samtools index"));
            assertEquals(2,HapconOriginal.run(new String[]{"--bam",bam.toString(),"--mpileup","x","--out",dir.resolve("ambiguous").toString()},ps,ps));
            assertEquals(2,HapconOriginal.run(new String[]{"--bam",bam.toString(),"--iid","../../bad","--out",dir.resolve("unsafe").toString()},ps,ps));
        }
    }

    @Test void rejectsInputSpecificQualitiesAndStaleDestinations() throws IOException {
        try(var ps=new PrintStream(OutputStream.nullOutputStream())) {
            assertEquals(2,HapconOriginal.run(new String[]{"--mpileup","counts","--baseq","10","--out",dir.resolve("invalid").toString()},ps,ps));
            assertTrue(Files.readString(dir.resolve("invalid/WARNINGS.md")).contains("BAM filters"));
            Path out=Files.createDirectory(dir.resolve("existing"));Files.writeString(out.resolve("untouched"),"old");
            assertEquals(2,HapconOriginal.run(new String[]{"--mpileup","x","--out",out.toString()},ps,ps));
            assertEquals("old",Files.readString(out.resolve("untouched")));
        }
    }
}
