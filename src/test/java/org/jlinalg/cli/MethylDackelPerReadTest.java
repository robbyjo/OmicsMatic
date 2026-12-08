/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MethylDackelPerReadTest {
    @TempDir Path dir;
    void inputs() throws IOException {
        Files.writeString(dir.resolve("cg.fa"),">chrX\nACGCGCGTACGCGCGA\n");
        Files.writeString(dir.resolve("cg.fa.fai"),"chrX\t16\t6\t16\t17\n");
        var h = new SAMFileHeader();
        h.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        h.addSequence(new SAMSequenceRecord("chrX",16));
        try(var bam=new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(h,true,dir.resolve("cg.bam").toFile())) {
            add(bam,h,"top",1,"8M","ATGCGTGT","IIIIIIII",0,null);
            add(bam,h,"bottom",1,"8M","ACACGCGT","IIIIIIII",16,null);
            add(bam,h,"quality",1,"4M","ACGC","!!II",0,null);
            add(bam,h,"gapped",2,"2M1D2M1I1M","TGTGCT","IIIIII",16,"CT");
            add(bam,h,"empty",8,"2M","TA","II",0,null);
        }
    }
    void add(SAMFileWriter bam,SAMFileHeader h,String name,int pos,String cigar,String bases,String quality,int flags,String xg) {
        var r=new SAMRecord(h);r.setReadName(name);r.setReferenceName("chrX");r.setAlignmentStart(pos);
        r.setCigarString(cigar);r.setReadString(bases);r.setBaseQualityString(quality);r.setFlags(flags);r.setMappingQuality(60);
        if(xg!=null)r.setAttribute("XG",xg);
        bam.addAlignment(r);
    }
    int run(String out,String... extra) {
        var args=new ArrayList<>(List.of("methyldackel","per-read","--bam",dir.resolve("cg.bam").toString(),
                "--reference",dir.resolve("cg.fa").toString(),"--out",dir.resolve(out).toString(),"--no-config"));
        args.addAll(List.of(extra));
        try(var quiet=new PrintStream(OutputStream.nullOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new),quiet,quiet);
        }
    }
    List<String> rows(String out) throws IOException {return Files.readAllLines(dir.resolve(out+"/reads.tsv"));}
    @Test void exactStrandsQualityTraversalAndEmptyReads() throws IOException {
        inputs();
        assertEquals(0,run("source"));
        assertEquals(List.of("top\tchrX\t0\t33.333333\t3","bottom\tchrX\t0\t66.666667\t3",
            "quality\tchrX\t0\t100.000000\t2","gapped\tchrX\t1\t0.000000\t1","empty\tchrX\t7\t0.0\t0"),rows("source"));
        assertTrue(Files.readString(dir.resolve("source/WARNINGS.md")).contains("low-quality"));
        assertEquals(0,run("strict","--quality-mode","strict"));
        assertEquals("quality\tchrX\t0\t100.000000\t1",rows("strict").get(2));
    }
    @Test void regionSelectsStartsAndRequireMaskAcceptsAnyMatchingBit() throws IOException {
        inputs();
        assertEquals(0,run("region","--region","chrX:2-4","--require-flags","80"));
        assertEquals(List.of("gapped\tchrX\t1\t0.000000\t1"),rows("region"));
        assertEquals(0,run("empty","--region","chrX:14-16"));assertTrue(rows("empty").isEmpty());
    }
    @Test void malformedRegionAndMissingIndexDoNotPublishPartialResults() throws IOException {
        inputs();
        assertEquals(2,run("bad","--region","other:1-2"));assertFalse(Files.exists(dir.resolve("bad/reads.tsv")));
        Files.delete(dir.resolve("cg.bai"));assertEquals(3,run("skip"));
        assertTrue(Files.readString(dir.resolve("skip/WARNINGS.md")).contains("samtools index"));
        assertFalse(Files.exists(dir.resolve("skip/reads.tsv")));
    }
}
