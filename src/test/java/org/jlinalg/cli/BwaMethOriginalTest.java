/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BwaMethOriginalTest {
    @TempDir Path temp;
    @Test void missingPrerequisitesSkipAndExistingDestinationIsProtected() throws IOException {
        var err=new ByteArrayOutputStream();
        String[] args={"index","--reference",temp.resolve("missing.fa").toString(),"--out",temp.resolve("res").toString()};
        assertEquals(3,BwaMethCli.run(args,System.out,new PrintStream(err)));
        assertTrue(Files.readString(temp.resolve("res/WARNINGS.md")).contains("SKIP3"));
        assertTrue(Files.exists(temp.resolve("res/manifest.yaml")));
        assertFalse(Files.exists(temp.resolve("res/reference.fa")));
        assertEquals(2,BwaMethCli.run(args,System.out,new PrintStream(err)));
        assertTrue(Files.readString(temp.resolve("res/analysis-status.json")).contains("skipped"));
    }
    @Test void fastqInputLayoutChecksBothLanesAndHistoricalInterleaving() throws IOException {
        Path one=temp.resolve("lane.r1.fastq"),two=temp.resolve("lane.r2.fastq");
        String payload="\nACGT\n+\nIIII\n";
        Files.writeString(one,"@instrument 1:N"+payload+"@instrument 2:N"+payload);
        assertDoesNotThrow(()->BwaMethAudit.layout(one,null,true));
        assertThrows(IOException.class,()->BwaMethAudit.layout(one,null,false));
        Files.writeString(one,"@x/1"+payload);
        Files.writeString(two,"@x/2"+payload);
        assertDoesNotThrow(()->BwaMethAudit.layout(one,two,false));
        Files.writeString(two,"@y/2"+payload);
        assertThrows(IOException.class,()->BwaMethAudit.layout(one,two,false));
        assertEquals("lane",BwaMethOriginal.defaultGroup(one,two));
    }
    @Test void verifiesIndexCoordinatesForBothConvertedStrands() throws IOException {
        String converted=BwaMethOriginal.CONVERTED;
        for (String name:BwaMethOriginal.INDEX) Files.writeString(temp.resolve(name),"x");
        Files.write(temp.resolve(converted+".pac"),new byte[4]);
        Path ann=temp.resolve(converted+".ann");
        Files.writeString(ann,"8 2 11\n0 rchr1 (null)\n0 4 0\n0 fchr1 (null)\n4 4 0\n");
        assertDoesNotThrow(()->BwaMethAudit.index(temp,Map.of("chr1",4)));
        Files.writeString(ann,"8 2 11\n0 rchr1 (null)\n0 4 0\n0 fchr1 (null)\n3 4 0\n");
        assertThrows(IOException.class,()->BwaMethAudit.index(temp,Map.of("chr1",4)));
    }
    @Test void verifiesEveryOriginalReadAndConversionTag() throws IOException {
        Path one=temp.resolve("one.fastq"),sam=temp.resolve("source.sam");
        Files.writeString(one,"@r1\nACTA\n+\nIIII\n");
        String header="@SQ\tSN:chr1\tLN:900\n@PG\tID:bwa-meth\tPN:bwa-meth\tVN:0.2.2\n";
        String row="r1\t0\tchr1\t20\t60\t4M\t*\t0\t0\tACTA\tIIII\tYC:Z:CT\tYD:Z:f\n";
        Files.writeString(sam,header+row);
        var good=BwaMethAudit.alignment(sam,Map.of("chr1",900),one,null,false,false);
        assertEquals(1L,good.get("primary"));assertEquals(1L,good.get("mapped_forward_reference"));
        Files.writeString(sam,header+row.replace("ACTA","ATTA"));
        assertThrows(IOException.class,()->BwaMethAudit.alignment(sam,Map.of("chr1",900),one,null,false,false));
        Files.writeString(sam,header+row.replace("YD:Z:f","YC:Z:CT"));
        assertThrows(IOException.class,()->BwaMethAudit.alignment(sam,Map.of("chr1",900),one,null,false,false));
        Files.writeString(one,"@r1\nACTA\n+\nIIII\n@r2\nACTA\n+\nIIII\n");
        Files.writeString(sam,header+row);
        assertThrows(IOException.class,()->BwaMethAudit.alignment(sam,Map.of("chr1",900),one,null,false,false));
    }
    @Test void countsOriginalUnmappedReverseOrientationWithoutRewritingSequence() throws IOException {
        Path fq=temp.resolve("one.fastq"),sam=temp.resolve("original.sam");
        Files.writeString(fq,"@r1\nACGA\n+\nBCDE\n");
        Files.writeString(sam,"@SQ\tSN:chr1\tLN:900\n@PG\tID:bwa-meth\tPN:bwa-meth\tVN:0.2.2\n"
                +"r1\t20\t*\t0\t0\t*\t*\t0\t0\tACGA\tEDCB\tYC:Z:CT\n");
        var result=BwaMethAudit.alignment(sam,Map.of("chr1",900),fq,null,false,false);
        assertEquals(1L,result.get("unmapped_reverse"));
        assertEquals(0L,result.get("unmapped_reverse_symmetric_quality"));
        assertEquals(0L,result.get("mapped"));
        Files.writeString(sam,Files.readString(sam).replace("EDCB","BCDE"));
        assertThrows(IOException.class,()->BwaMethAudit.alignment(sam,Map.of("chr1",900),fq,null,false,false));
    }
    @Test void missingShebangInterpreterIsSkippedButAnUpstreamExitRemainsFailure() throws Exception {
        org.junit.jupiter.api.Assumptions.assumeTrue(File.separatorChar=='/');
        Path executable=temp.resolve("test-tool"),log=temp.resolve("runtime.log");
        var runtime=new BwaMethOriginal.Runtime(executable,executable,executable,"/usr/bin:/bin",10,log);
        Files.writeString(executable,"#!/no/such/bwameth-interpreter\n");
        assertTrue(executable.toFile().setExecutable(true));
        assertThrows(NoSuchFileException.class,()->runtime.execute(java.util.List.of(executable.toString()),temp,null));
        Files.writeString(executable,"#!/bin/sh\nexit 2\n");
        IOException failed=assertThrows(IOException.class,()->runtime.execute(java.util.List.of(executable.toString()),temp,null));
        assertFalse(failed instanceof NoSuchFileException);
    }
    @Test void rejectsOriginalContigAliasBeforeEitherHistoricalWorkflow() throws IOException {
        Path fa=temp.resolve("reference.fa");
        Files.writeString(fa,">chr1\nACTG\n>rchr1\nCCAC\n");
        var err=assertThrows(IOException.class,()->BwaMethAudit.reference(fa));
        assertTrue(err.getMessage().contains("Rename these contigs consistently"));
        assertTrue(err.getMessage().contains("rchr1"));
        Files.writeString(fa,">chr1:101-900\nACTG\n");
        assertTrue(assertThrows(IOException.class,()->BwaMethAudit.reference(fa)).getMessage().contains("truncates colon-containing"));
    }
    @Test void rejectsDuplicateOrEmptyContigs() throws IOException {
        Path fa=temp.resolve("r.fa");
        Files.writeString(fa,">chr1 description\nACTG\nNN\n>chr2\nCC\n");
        assertEquals(Map.of("chr1",6,"chr2",2),BwaMethAudit.reference(fa));
        Files.writeString(fa,">chr1\nA\n>chr1 alias\nT\n");
        assertThrows(IOException.class,()->BwaMethAudit.reference(fa));
        Files.writeString(fa,">chr1\n>chr2\nA\n");
        assertThrows(IOException.class,()->BwaMethAudit.reference(fa));
    }
}
