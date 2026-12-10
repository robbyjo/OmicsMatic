/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Biobambam2OriginalTest {
    @TempDir Path tmp;
    private int run(String op,String... args){
        try(var io=new PrintStream(OutputStream.nullOutputStream())){return Biobambam2Original.run(op,args,io,io);}
    }
    private Path bam(String name){
        var h=new SAMFileHeader();h.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        var r=new SAMRecord(h);r.setReadName(name);r.setReadString("ACGT");r.setBaseQualityString("IIII");r.setReadUnmappedFlag(true);
        Path b=tmp.resolve(name+".bam");
        try(var w=new SAMFileWriterFactory().makeBAMWriter(h,true,b.toFile())){w.addAlignment(r);}return b;
    }
    @Test void coversThreeStudyStagesAndTwoVersions(){
        assertEquals(0,run("mark-original","--help"));assertTrue(Biobambam2Original.HELP.contains("study-stream"));
        assertTrue(Biobambam2Original.HELP.contains("2.0.76"));
    }
    @Test void unavailableInputSkipsWithoutBam()throws Exception{
        Path out=tmp.resolve("missing");assertEquals(3,run("find-original","--bam",tmp.resolve("absent").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Missing --bam"));assertFalse(Files.exists(out.resolve("reads.bam")));
    }
    @Test void indexingIsScopedToTheQualifiedOriginalMarker()throws Exception{
        Path out=tmp.resolve("bad-index-mode");
        assertEquals(2,run("mark-original","--engine","study-stream","--index","--bam","absent","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--index"));
    }
    @Test void unknownMarkingEngineIsExplicit(){
        assertEquals(2,run("mark-original","--engine","auto","--bam","missing","--out",tmp.resolve("engine").toString()));
    }
    @Test void olderEditionOnlyAllowsItsQualifiedOperation()throws Exception{
        Path out=tmp.resolve("scope");assertEquals(2,run("find-original","--version","2.0.76","--bam","absent","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("qualified for mark-original"));
    }
    @Test void missingRankIsInputFailure()throws Exception{
        Path p=bam("unranked");Path out=tmp.resolve("rank");
        assertEquals(2,run("auxmerge-original","--bam",p.toString(),"--source-bam",p.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("rank_name"));
    }
    @Test void qualifiedBamWithMissingBinaryGivesRecovery()throws Exception{
        Path out=tmp.resolve("no-bin");assertEquals(3,run("clip-original","--bam",bam("input").toString(),"--bin-dir",tmp.resolve("no-software").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("install_original.py"));assertFalse(Files.exists(out.resolve("reads.bam")));
    }
}
