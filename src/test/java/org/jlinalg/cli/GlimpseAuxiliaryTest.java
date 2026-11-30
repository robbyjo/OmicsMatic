/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.seekablestream.SeekableFileStream;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.*;
import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.sequence.FastaIndexes;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class GlimpseAuxiliaryTest {
    @TempDir Path temporary;
    private static final GlimpseRequest.Limits LIMITS=new GlimpseRequest.Limits(120000,10,100000000,100000000,100000000,1000,10000,10,10000,200000,1000000,64000000,1000,10000,NextflowProcess.Limits.health());
    private Path fasta(String name,boolean extra)throws Exception {
        Path p=temporary.resolve(name);Files.writeString(p,">chr22\n"+"A".repeat(100000)+"\n"+(extra?">unused\n"+"C".repeat(100)+"\n":""));FastaIndexes.build(p).write(Path.of(p+".fai"));return p;
    }
    private GlimpseReference.Reference reference(Path fasta)throws Exception { return GlimpseReference.fasta(new GlimpseRequest.Fasta(fasta,Path.of(fasta+".fai"),"FASTA",null),temporary.resolve("unused-native.fa"),LIMITS,()->{}); }
    @Test void plainFastaRequiresItsCompleteOriginalFai()throws Exception {
        Path f=fasta("reference.fa",false);assertEquals(100000,reference(f).dictionary().getSequence("chr22").getSequenceLength());
        Files.writeString(Path.of(f+".fai"),"chr22\t99999\t7\t100000\t100001\n");assertThrows(IOException.class,()->reference(f));
    }
    @Test void originalBgzfFastaGziIsIndependentlyBoundToEveryBlock()throws Exception {
        Path f=fasta("original.fa",false),gzip=temporary.resolve("original.fa.gz"),gzi=Path.of(gzip+".gzi");
        try(var out=new BlockCompressedOutputStream(gzip.toFile())) { out.write(Files.readAllBytes(f)); }
        // Independent GZI fixture from physical BGZF BSIZE/ISIZE fields.
        byte[] bytes=Files.readAllBytes(gzip);var entries=new ArrayList<long[]>();long decoded=0;int at=0;
        while(at<bytes.length-28) {
            if(at>0)entries.add(new long[]{at,decoded});int block=Short.toUnsignedInt(ByteBuffer.wrap(bytes,at+16,2).order(ByteOrder.LITTLE_ENDIAN).getShort())+1;
            decoded+=Integer.toUnsignedLong(ByteBuffer.wrap(bytes,at+block-4,4).order(ByteOrder.LITTLE_ENDIAN).getInt());at+=block;
        }
        var raw=ByteBuffer.allocate(8+entries.size()*16).order(ByteOrder.LITTLE_ENDIAN);raw.putLong(entries.size());for(long[] e:entries)raw.putLong(e[0]).putLong(e[1]);Files.write(gzi,raw.array());Files.copy(Path.of(f+".fai"),Path.of(gzip+".fai"));
        Path plain=temporary.resolve("decoded.fa");var value=GlimpseReference.fasta(new GlimpseRequest.Fasta(gzip,Path.of(gzip+".fai"),"FASTA_BGZF",gzi),plain,LIMITS,()->{});
        assertTrue(value.decodedCopy());assertArrayEquals(Files.readAllBytes(f),Files.readAllBytes(plain));
        raw.putLong(8,1);Files.write(gzi,raw.array());assertThrows(IOException.class,()->GlimpseReference.fasta(new GlimpseRequest.Fasta(gzip,Path.of(gzip+".fai"),"FASTA_BGZF",gzi),temporary.resolve("bad.fa"),LIMITS,()->{}));
    }
    @Test void completeThreeColumnMapIsRetainedWithoutChromosomeAliasInference()throws Exception {
        Path map=temporary.resolve("map.gmap");String text="pos\tchr\tcM\n0\t22\t-0.1\n1000\t22\t0.0\n2000\t22\t0.2\n";Files.writeString(map,text);
        assertEquals(3,GlimpseReference.map(map,LIMITS,()->{}));assertEquals(text,Files.readString(map));
        Files.writeString(map,text+"3000 22 NaN\n");assertThrows(IOException.class,()->GlimpseReference.map(map,LIMITS,()->{}));
    }
    private SAMFileHeader header(boolean extra)throws Exception {
        var h=new SAMFileHeader();h.setSortOrder(SAMFileHeader.SortOrder.coordinate);h.addSequence(new SAMSequenceRecord("chr22",100000));if(extra)h.addSequence(new SAMSequenceRecord("unused",100));
        for(String id:List.of("lane1","lane2")) { var rg=new SAMReadGroupRecord(id);rg.setSample("reported-SM");h.addReadGroup(rg); }return h;
    }
    private SAMRecord read(SAMFileHeader header,String name,String contig,int position) {
        var r=new SAMRecord(header);r.setReadName(name);r.setReferenceName(contig);r.setAlignmentStart(position);r.setReadString("AAAAAAAAAA");r.setBaseQualityString("IIIIIIIIII");r.setCigarString("10M");r.setMappingQuality(60);r.setAttribute("RG","lane1");return r;
    }
    private Path bam(boolean extra)throws Exception {
        Path file=temporary.resolve("original.bam");var header=header(extra);
        try(var writer=new SAMFileWriterFactory().makeBAMWriter(header,true,file)) { writer.addAlignment(read(header,"r1","chr22",1));writer.addAlignment(read(header,"r2","chr22",50)); }
        try(var reader=SamReaderFactory.makeDefault().enable(SamReaderFactory.Option.INCLUDE_SOURCE_IN_RECORDS).open(file)) { BAMIndexer.createIndex(reader,Path.of(file+".bai")); }return file;
    }
    private GlimpseRequest.Alignment alignment(Path file,String format,String indexFormat) { return new GlimpseRequest.Alignment(file,Path.of(file+"."+indexFormat.toLowerCase(Locale.ROOT)),format,indexFormat,new GlimpseRequest.Sample("explicit-ID",2)); }
    @Test void wholeBamIndexAndAvailableSampleEvidenceRemainDistinctFromExplicitIdentity()throws Exception {
        Path file=bam(true);byte[] before=Files.readAllBytes(file);var value=GlimpseAlignments.inspect(alignment(file,"BAM","BAI"),null,"chr22",LIMITS,()->{});
        assertEquals(2,value.records());assertEquals(2,value.mapped());assertEquals(Set.of("reported-SM"),value.reportedSamples());assertEquals(0,value.mappedByContig().get("unused"));assertArrayEquals(before,Files.readAllBytes(file));
        assertThrows(IOException.class,()->GlimpseAlignments.inspect(new GlimpseRequest.Alignment(file,Path.of(file+".bai"),"BAM","CSI",new GlimpseRequest.Sample("explicit-ID",2)),null,"chr22",LIMITS,()->{}));
    }
    @Test void unusedCramHeaderContigDoesNotRequireAnUnneededFastaSequence()throws Exception {
        Path full=fasta("full.fa",true),partial=fasta("partial.fa",false),bam=bam(true),cram=temporary.resolve("original.cram");
        try(var reader=SamReaderFactory.makeDefault().open(bam);var writer=new SAMFileWriterFactory().makeCRAMWriter(reader.getFileHeader(),true,cram,full)) { for(var r:reader)writer.addAlignment(r); }
        try(var in=new SeekableFileStream(cram.toFile());var out=Files.newOutputStream(Path.of(cram+".crai"))) { CRAMCRAIIndexer.writeIndex(in,out); }
        var value=GlimpseAlignments.inspect(alignment(cram,"CRAM","CRAI"),reference(partial),"chr22",LIMITS,()->{});
        assertTrue(value.complete());assertEquals(2,value.mapped());assertThrows(NextflowProcess.Unavailable.class,()->GlimpseAlignments.inspect(alignment(cram,"CRAM","CRAI"),null,"chr22",LIMITS,()->{}));
    }
    @Test void corruptedOriginalAlignmentIndexCannotBecomeACompletedInput()throws Exception {
        Path file=bam(false);Files.write(Path.of(file+".bai"),new byte[]{1,2,3});assertThrows(IOException.class,()->GlimpseAlignments.inspect(alignment(file,"BAM","BAI"),null,"chr22",LIMITS,()->{}));
    }
    @Test void expectedMarkerJoinRetainsExactAlleleOccurrencesAndAllLedgerSuffixes()throws Exception {
        GlimpseMarkers.Store reference,target;
        try(var w=new GlimpseMarkers.Writer(temporary.resolve("ref"),LIMITS,()->{})) {
            w.row(new GlimpseMarkers.Marker(10,"A","C",false));w.row(new GlimpseMarkers.Marker(10,"A","C",true));w.row(new GlimpseMarkers.Marker(20,"G","T",true));reference=w.finish();
        }
        try(var w=new GlimpseMarkers.Writer(temporary.resolve("target"),LIMITS,()->{})) {
            w.row(new GlimpseMarkers.Marker(10,"A","C",true));w.row(new GlimpseMarkers.Marker(20,"G","T",true));w.row(new GlimpseMarkers.Marker(30,"T","C",true));target=w.finish();
        }
        var join=GlimpseExpectedMarkers.build(reference,target,false,temporary.resolve("expected"),LIMITS,()->{});
        assertEquals(1,join.expected().records());assertEquals(2,join.matchedTargetOccurrences());assertEquals(1,join.targetOnlyRows());
        try(var r=join.expected().open(()->{})) { assertEquals(20,r.next().position());assertNull(r.next());r.finish(); }
    }
}
