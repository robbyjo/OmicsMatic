/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class AngsdCountsTest {
    @TempDir Path stage;

    private static SAMFileHeader header() {
        var h=new SAMFileHeader();h.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        h.addSequence(new SAMSequenceRecord("X",12000));return h;
    }
    private static SAMRecord read(SAMFileHeader h,String name,int flag,int pos,int mapq,String cigar,String seq) {
        var r=new SAMRecord(h);r.setReadName(name);r.setFlags(flag);r.setReferenceName("X");
        r.setAlignmentStart(pos);r.setMappingQuality(mapq);r.setCigarString(cigar);r.setReadString(seq);
        r.setBaseQualityString("I".repeat(seq.length()));return r;
    }
    private Path bam(SAMFileHeader h,SAMRecord... records) {
        var p=stage.resolve("reads.bam");
        try(var w=new SAMFileWriterFactory().makeBAMWriter(h,true,p)) {for(var r:records) w.addAlignment(r);}
        return p;
    }
    private int run(Path bam,String dir,String... more) {
        var args=new ArrayList<>(List.of("--bam",bam.toString(),"--region","X","--out",stage.resolve(dir).toString()));
        args.addAll(Arrays.asList(more));return AngsdCounts.run(args.toArray(String[]::new),System.out,System.err);
    }
    private List<String> rows(String dir) throws Exception {
        try(var stream=new GZIPInputStream(Files.newInputStream(stage.resolve(dir+"/counts.icnts.gz")))) {
            var bytes=ByteBuffer.wrap(stream.readAllBytes()).order(ByteOrder.LITTLE_ENDIAN);
            var data=new ArrayList<String>();while(bytes.hasRemaining()) data.add(bytes.getInt()+" "+bytes.getInt()+" "+bytes.getInt()+" "+bytes.getInt()+" "+bytes.getInt());
            return data;
        }
    }
    @Test void cigarTileBoundariesQualityAndMissingQualities() throws Exception {
        var h=header();var a=read(h,"a",0,4095,30,"1S2M1I1M1D1M1H","TACGTA");
        a.setBaseQualityString("II!III");
        var b=read(h,"b",16,4095,30,"1=1X2N2M","CGNT");b.setBaseQualityString("*");
        assertEquals(0,run(bam(h,a,b),"x","--min-mapq","30","--min-baseq","30"));
        assertEquals(List.of("4095 1 1 0 0","4096 0 0 1 0","4097 0 0 0 1","4099 1 0 0 0","4100 0 0 0 1"),rows("x"));
    }
    @Test void defaultsKeepSecondarySupplementaryAndDoubleCountOverlappingMates() throws Exception {
        var h=header();var input=bam(h,read(h,"p",67,10,40,"2M","AA"),read(h,"p",131,10,40,"2M","CC"),
                read(h,"s",256,10,40,"2M","GG"),read(h,"s2",2048,10,40,"2M","TT"),
                read(h,"dup",1024,10,40,"2M","AA"),read(h,"bad",512,10,40,"2M","AA"),read(h,"orphan",65,10,40,"2M","CC"));
        assertEquals(0,run(input,"a"));
        assertEquals(List.of("10 1 1 1 1","11 1 1 1 1"),rows("a"));
        assertEquals(0,run(input,"b","--proper-pairs","false","--remove-bads","false","--min-depth","6"));
        assertEquals(List.of("10 2 2 1 1","11 2 2 1 1"),rows("b"));
        assertEquals(0,run(input,"none","--min-depth","7"));assertTrue(rows("none").isEmpty());
        assertTrue(Files.readString(stage.resolve("none/WARNINGS.md")).contains("No sites survived"));
    }
    @Test void asymmetricSourceTrimsOnForwardAndReverseReads() throws Exception {
        var h=header();var input=bam(h,read(h,"forward",0,10,30,"4M","AAAA"),read(h,"reverse",16,10,30,"4M","CCCC"));
        assertEquals(0,run(input,"x","--trim5","2","--trim3","1"));
        assertEquals(List.of("10 0 1 0 0","11 0 1 0 0","12 1 1 0 0","13 1 0 0 0"),rows("x"));
    }
    @Test void uniquenessMatchesVersionAndTagOrder() throws Exception {
        var h=header();var a=read(h,"leading-string",0,1,30,"1M","A");a.setAttribute("A0","text");a.setAttribute("X0",2);
        var b=read(h,"best",0,2,30,"1M","C");b.setAttribute("X0",1);
        var c=read(h,"no-best",0,3,30,"1M","G");c.setAttribute("A0","text");
        var input=bam(h,a,b,c);
        assertEquals(0,run(input,"old","--unique-only","true"));
        assertEquals(0,run(input,"new","--unique-only","true","--version","0.944"));
        assertEquals(3,rows("old").size());assertEquals(2,rows("new").size());
        assertTrue(Files.readString(stage.resolve("new/WARNINGS.md")).contains("lacked an X0"));
    }
    @Test void absenceAndInvalidRegionGiveActionableStatus() throws Exception {
        assertEquals(3,run(stage.resolve("missing.bam"),"missing"));
        var h=header();var input=bam(h,read(h,"a",0,1,30,"1M","A"));
        var out=stage.resolve("region");
        assertEquals(2,AngsdCounts.run(new String[]{"--bam",input.toString(),"--region","X:12000-12001","--out",out.toString()},System.out,System.err));
        assertFalse(Files.exists(out.resolve("counts.icnts.gz")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("outside"));
    }
}
