/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BamscaleOriginalTest {
    @TempDir Path tmp;
    int run(String... args) {
        try(var q=new PrintStream(OutputStream.nullOutputStream())) {
            return BamscaleOriginal.run(args,q,q);
        }
    }
    Path bam() throws IOException {
        var header=new SAMFileHeader(); header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        header.addSequence(new SAMSequenceRecord("chr1",500)); header.addSequence(new SAMSequenceRecord("chrEmpty",100));
        Path bam=tmp.resolve("input reads.bam");
        try(var writer=new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header,true,bam.toFile())) {
            for(int i=0;i<3;i++) {
                var r=new SAMRecord(header);r.setReadName("read"+i);r.setReadString("AAAA");r.setBaseQualityString("IIII");
                r.setCigarString("4M");r.setAlignmentStart(3+i*4);r.setReferenceName("chr1");r.setMappingQuality(30);
                r.setDuplicateReadFlag(i==2);writer.addAlignment(r);
            }
        }
        return bam;
    }

    @Test void helpIncludesSourceAndRecovery() {
        assertEquals(0,run("--help"));
        for(String word:List.of("v0.0.9","--rpm-denominator","log2.bw","WARNINGS.md","coordinate-sorted"))
            assertTrue(BamscaleOriginal.HELP.contains(word));
    }
    @Test void baiMetadataIncludesDuplicateAndEmptyChromosome() throws IOException {
        assertEquals(3,BamscaleOriginal.readLibrary(bam()).mapped());
    }
    @Test void missingInputOrAdjacentIndexHasRecovery() throws IOException {
        Path missing=tmp.resolve("missing"), bam=bam();
        Path index=tmp.resolve("input reads.bai");assertTrue(Files.deleteIfExists(index));
        assertEquals(3,run("--bam",bam.toString(),"--out",missing.toString()));
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("samtools index"));
        assertFalse(Files.exists(missing.resolve("positive.bw")));
    }
    @Test void failedRuntimeLeavesActionAndNoTracks() throws IOException {
        Path out=tmp.resolve("failed");
        assertEquals(3,run("--bam",bam().toString(),"--bamscale",tmp.resolve("missing binary").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("v0.0.9"));
        assertFalse(Files.exists(out.resolve("log2.bw")));
    }
    @Test void invalidDenominatorIsActionable() throws IOException {
        Path out=tmp.resolve("negative");
        assertEquals(2,run("--bam",bam().toString(),"--rpm-denominator","0","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("whole-library"));
        assertEquals(2,run("--normalization","none","--rpm-denominator","3","--out",tmp.resolve("conflict").toString()));
    }
    @Test void unsafeNegativeDisplayFailsBeforeLaunchingTheSource() throws IOException {
        Path out=tmp.resolve("endseqr");
        assertEquals(2,run("--negative-reverse","true","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("invert negative.bw"));
        assertFalse(Files.exists(out.resolve("negative.bw")));
    }
    @Test void truncationOrInvalidMagicCannotPublish() throws IOException {
        Path p=Files.write(tmp.resolve("header.bw"),new byte[90]);
        assertThrows(IOException.class,()->BamscaleOriginal.validateBigWig(p));
        try(var w=new RandomAccessFile(p.toFile(),"rw")) {w.writeInt(0x26fc8f88);}
        assertThrows(IOException.class,()->BamscaleOriginal.validateBigWig(p));
    }
}
