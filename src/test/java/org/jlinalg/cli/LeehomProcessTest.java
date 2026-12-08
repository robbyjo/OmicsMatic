/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LeehomProcessTest {
    @TempDir Path stage;
    private static final String INSERT="TATCGCTGTTAGCTGTCCATGAAGCCTTGA";
    private static final String R1=INSERT+"AGATCGGAAGAGCACACGTCTGAACTCCAG";
    private static final String R2=revcomp(INSERT)+"AGATCGGAAGAGCGTCGTGTAGGGAAAGAG";
    private static String revcomp(String s) {
        StringBuilder rc=new StringBuilder();
        for(int i=s.length()-1;i>=0;i--) rc.append("TGCA".charAt("ACGT".indexOf(s.charAt(i))));
        return rc.toString();
    }
    private static String fastq(String name,String seq) {
        return "@"+name+"\n"+seq+"\n+\n"+"I".repeat(seq.length())+"\n";
    }
    private static List<String> lines(Path path) throws Exception {
        try (var r=FollowupSupport.textReader(path)) {return r.lines().toList();}
    }

    @Test void pairedFastqAppliesPostfiltersOnlyToSelectedFile() throws Exception {
        Path a=stage.resolve("a.fq"),b=stage.resolve("b.fq"),out=stage.resolve("pairs");
        Files.writeString(a,fastq("P/1 left comment",R1));
        Files.writeString(b,fastq("P/2 right comment",R2));
        assertEquals(0,LeehomProcess.run(new String[]{"--revision","p071","--r1",a.toString(),"--r2",b.toString(),
                "--min-overlap","11","--min-length","31","--seed","7","--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("report.tsv")).contains("Total\t2"));
        assertEquals("@P/1 left comment",lines(out.resolve("reads.fq.gz")).get(0));
        assertEquals(INSERT,lines(out.resolve("reads.fq.gz")).get(1));
        assertTrue(lines(out.resolve("eligible-merged.fq.gz")).isEmpty());
        assertTrue(Files.readString(out.resolve("study-filter.tsv")).contains("11\t31\t1\t0\t0\t1\t0"));
        assertTrue(Files.readString(out.resolve("report.tsv")).contains("Merged (trimming)\t1"));
        Path singleDriver=stage.resolve("single-driver");
        assertEquals(0,LeehomProcess.run(new String[]{"--revision","p071","--driver","single","--r1",a.toString(),
                "--r2",b.toString(),"--seed","7","--out",singleDriver.toString()},System.out,System.err));
        assertEquals("@P",lines(singleDriver.resolve("reads.fq.gz")).get(0));
    }

    @Test void keyFailureInSingleFastqRetainsOriginalReadIdentifier() throws Exception {
        Path a=stage.resolve("single.fq"),out=stage.resolve("single");
        Files.writeString(a,fastq("read sample comment",R1));
        assertEquals(0,LeehomProcess.run(new String[]{"--r1",a.toString(),"--key1","GGG","--out",out.toString()},System.out,System.err));
        assertEquals("@read sample comment",lines(out.resolve("reads.fail.fq.gz")).get(0));
        assertEquals(R1,lines(out.resolve("reads.fail.fq.gz")).get(1));
        assertTrue(Files.readString(out.resolve("report.tsv")).contains("Failed Key\t1"));
    }

    @Test void trailingMateAndMissingFileProduceDistinctTerminalStatus() throws Exception {
        Path a=stage.resolve("first.fq"),b=stage.resolve("second.fq"),out=stage.resolve("invalid");
        Files.writeString(a,fastq("P/1",R1));
        Files.writeString(b,fastq("P/2",R2)+fastq("EXTRA/2",R2));
        assertEquals(2,LeehomProcess.run(new String[]{"--r1",a.toString(),"--r2",b.toString(),"--out",out.toString()},System.out,System.err));
        assertFalse(Files.exists(out.resolve("reads.fq.gz")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("extra reads"));
        assertEquals(3,LeehomProcess.run(new String[]{"--bam",stage.resolve("absent.bam").toString(),"--out",stage.resolve("skip").toString()},System.out,System.err));
    }

    @Test void bamRespectsReadFlagsEncounterOrderAndDuplicateOriginals() throws Exception {
        var header=new SAMFileHeader();
        Path input=stage.resolve("in.bam"),out=stage.resolve("out");
        try (var writer=new SAMFileWriterFactory().makeBAMWriter(header,true,input)) {
            SAMRecord second=record(header,"P",141,R2), first=record(header,"P",77,R1);
            second.setAttribute("ZZ","earlier"); first.setAttribute("ZZ","later"); first.setAttribute("FF",4);
            writer.addAlignment(second); writer.addAlignment(first);
        }
        assertEquals(0,LeehomProcess.run(new String[]{"--bam",input.toString(),"--keep-original","true",
                "--min-overlap","11","--min-length","30","--seed","7","--out",out.toString()},System.out,System.err));
        var result=readBam(out.resolve("reads.bam"));
        assertEquals(3,result.size());
        assertEquals(4,result.get(0).getFlags());
        assertEquals("later",result.get(0).getStringAttribute("ZZ"));
        assertEquals(7,result.get(0).getIntegerAttribute("FF"));
        assertEquals(INSERT,result.get(0).getReadString());
        assertEquals(141|1024,result.get(1).getFlags());
        assertEquals(77|1024,result.get(2).getFlags());
        assertEquals(1,readBam(out.resolve("eligible-merged.bam")).size());
    }

    @Test void alignedBamRequiresExplicitOptionAndRetainsReadProvenance() throws Exception {
        var header=new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1",1000));
        Path input=stage.resolve("in.bam"),out=stage.resolve("allowed");
        try (var writer=new SAMFileWriterFactory().makeBAMWriter(header,true,input)) {
            SAMRecord r=record(header,"S",0,R1);
            r.setCigarString(R1.length()+"M");
            r.setReferenceName("chr1");r.setAlignmentStart(100);r.setMappingQuality(60);
            r.setAttribute("NM",1);writer.addAlignment(r);
        }
        assertEquals(2,LeehomProcess.run(new String[]{"--bam",input.toString(),"--out",stage.resolve("refused").toString()},System.out,System.err));
        assertEquals(0,LeehomProcess.run(new String[]{"--bam",input.toString(),"--allow-aligned","true","--keep-original","true","--out",out.toString()},System.out,System.err));
        var r=readBam(out.resolve("reads.bam"));
        assertEquals(2,r.size());
        assertEquals(1024,r.get(0).getFlags());
        assertEquals(1,r.get(1).getIntegerAttribute("FF"));
        assertEquals(1,r.get(1).getIntegerAttribute("NM"));
        assertTrue(r.get(1).getReadUnmappedFlag());
        assertEquals(0,r.get(1).getAlignmentStart());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Realign"));
    }

    @Test void bamFlagsMatchSignedAndUnsignedWireTypes() throws Exception {
        var header=new SAMFileHeader();
        Path in=stage.resolve("flags.bam"),out=stage.resolve("flags");
        char[] types={'C','S','I','c','s','i'};
        try (var writer=new LeehomBamWriter(header,in)) {
            for (char type:types) {
                SAMRecord first=record(header,"p"+type,77,R1),second=record(header,"p"+type,141,R2);
                second.setAttribute("FF",Character.isUpperCase(type) ? 4 : -4);
                LeehomBamWriter.remember(second,type);
                writer.addAlignment(first);writer.addAlignment(second);
            }
        }
        assertEquals(0,LeehomProcess.run(new String[]{"--bam",in.toString(),"--out",out.toString()},System.out,System.err));
        var merged=readBam(out.resolve("reads.bam"));
        assertEquals(List.of(3,3,3,255,65535,-1),merged.stream().map(r->r.getIntegerAttribute("FF")).toList());
        for (var r:merged) assertEquals('i',LeehomBamWriter.capture(r));
    }

    private static SAMRecord record(SAMFileHeader header,String name,int flags,String sequence) {
        var r=new SAMRecord(header);
        r.setReadName(name);r.setFlags(flags);r.setReadString(sequence);r.setBaseQualityString("I".repeat(sequence.length()));
        return r;
    }
    private static List<SAMRecord> readBam(Path p) throws Exception {
        try (var reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(p)) {
            var result=new ArrayList<SAMRecord>();
            for(var row:reader) result.add(row);
            return result;
        }
    }
}
