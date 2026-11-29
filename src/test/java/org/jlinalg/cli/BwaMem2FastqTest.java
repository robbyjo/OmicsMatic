/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.IOException;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.*;
import static org.junit.jupiter.api.Assertions.*;

class BwaMem2FastqTest {
    @TempDir(cleanup=CleanupMode.NEVER)Path root;
    BwaMem2Fastq.Limits limits(){return new BwaMem2Fastq.Limits(100000,100000,10000,10000,10000,100000);}
    @Test void wrappedRecordsAndOriginalIgnoredPlusMetadataFollowSourceWithoutRewriting()throws Exception {
        Path file=root.resolve("wrapped.fastq");String raw="@r/9 original comment\r\nac\r\nRn\r\n+different literal metadata\r\nJK\r\nLM\r\n";Files.writeString(file,raw);
        try(var input=new BwaMem2Fastq.Reader(file,limits(),()->{})){var read=input.next();assertEquals("r",read.sourceName());assertEquals("ACNN",read.projectedSequence());assertEquals("JKLM",read.qualityText());assertEquals(2,read.noncanonicalBases());assertNull(input.next());}
        assertEquals(raw,Files.readString(file));
    }
    @Test void pairedRolesUseFileOrderAndAnyOriginalDigitSuffixWhileKeepingDuplicates()throws Exception {
        Path one=root.resolve("one.fq"),two=root.resolve("two.fq");Files.writeString(one,"@r/3 first\nAC\n+\nJK\n@r/3 duplicate\nAC\n+\nJK\n");Files.writeString(two,"@r/7 second\nGT\n+\nLM\n@r/7 duplicate\nGT\n+\nLM\n");
        var result=BwaMem2Fastq.inspect(one,two,limits(),()->{});assertEquals(4L,result.get("original_reads"));assertEquals(2L,result.get("original_fragments"));assertEquals(4L,result.get("original_source_name_suffix_projections"));
    }
    @Test void truncatedQualityExtraMatesAndWholePopulationCapacityNeverAdmitPrefixes()throws Exception {
        Path one=root.resolve("one.fq"),two=root.resolve("two.fq");Files.writeString(one,"@r\nAC\n+\nJ\n");assertThrows(IOException.class,()->BwaMem2Fastq.inspect(one,null,limits(),()->{}));
        Files.writeString(one,"@r\nAC\n+\nJK\n");Files.writeString(two,"@r\nGT\n+\nLM\n@extra\nGT\n+\nLM\n");assertThrows(IOException.class,()->BwaMem2Fastq.inspect(one,two,limits(),()->{}));
        assertThrows(IOException.class,()->BwaMem2Fastq.inspect(one,null,new BwaMem2Fastq.Limits(100000,100000,1000,1000,1000,1),()->{}));
    }
}
