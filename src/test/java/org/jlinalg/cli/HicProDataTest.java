package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import htsjdk.samtools.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
class HicProDataTest {
    @TempDir Path temporary;
    static HicProRequest.Capacity capacity()throws Exception{return HicProRequest.parse(HicProRequestTest.request()).capacity();}
    Path write(String name,String text)throws IOException{Path p=temporary.resolve(name);Files.writeString(p,text);return p;}
    @Test void completeReferenceKeepsLiteralNamesAmbiguityAndSizeOrder()throws Exception{
        Path fasta=write("ref.fa",">chr2 extra\nAcgNry\n>chr1\nTT\n"),sizes=write("sizes","chr1\t2\nchr2\t6\n");var r=HicProData.reference(fasta,sizes,capacity(),()->{});assertEquals(List.of("chr1","chr2"),List.copyOf(r.sizes().keySet()));assertEquals(8,r.bases());assertEquals(3,r.ambiguousBases());
    }
    @Test void omittedContigDuplicateAliasAndInvalidBaseFailWithoutRepair()throws Exception{
        Path sizes=write("sizes","chr1\t2\n");for(String content:List.of(">chr1\nAC\n>chr2\nGT\n",">chr1\nAC\n>chr1\nGT\n",">1\nAC\n",">chr1\nA?\n")){Path f=write("ref"+UUID.randomUUID(),content);assertThrows(IOException.class,()->HicProData.reference(f,sizes,capacity(),()->{}));}
    }
    @Test void completeWrappedConcatenatedGzipPreservesBothMateNames()throws Exception{
        Path first=temporary.resolve("x_R1.fastq.gz"),second=write("x_R2.fastq","@fragment/2 other metadata\nACGT\n+\n!!!!\n@b/2\nNN\n+\n##\n");
        try(var output=Files.newOutputStream(first)){for(String text:List.of("@fragment/1 metadata\nAC\nGT\n+\n!!\n!!\n","@b/1\nNN\n+\n##\n")){var zipped=new GZIPOutputStream(output);zipped.write(text.getBytes(java.nio.charset.StandardCharsets.UTF_8));zipped.finish();}}
        Path all=temporary.resolve("all"),key=temporary.resolve("keys"),one=temporary.resolve("one"),two=temporary.resolve("two");var r=HicProData.fastqs(List.of(new HicProRequest.Library(first,second)),all,key,one,two,capacity(),()->{});assertEquals(2,r.pairs());assertEquals(6,r.firstBases());assertEquals(2,r.matePairsWithDifferentOriginalNames());assertEquals("fragment/1\nb/1\n",Files.readString(one));assertEquals("fragment/2\nb/2\n",Files.readString(two));assertEquals("fragment\nb\n",Files.readString(key));
    }
    @Test void fullMatePopulationAndJoinOrderCannotBeSilentlyReduced()throws Exception{
        Path first=write("one","@a/1\nAC\n+\n!!\n");int i=0;for(String text:List.of("@b/2\nAC\n+\n!!\n","@a/2\nAC\n+\n!\n","@a/2\nAC\n+\n!!\n@b/2\nAC\n+\n!!\n")){Path second=write("two"+i,text),scratch=Files.createDirectory(temporary.resolve("work"+i++));assertThrows(IOException.class,()->HicProData.fastqs(List.of(new HicProRequest.Library(first,second)),scratch.resolve("all"),scratch.resolve("keys"),scratch.resolve("1"),scratch.resolve("2"),capacity(),()->{}));}
    }
    @Test void damagedGzipTrailerAndInvalidUtf8CannotBecomeCompleteReads()throws Exception{
        Path gzip=temporary.resolve("bad.gz");try(var zipped=new GZIPOutputStream(Files.newOutputStream(gzip))){zipped.write("@x\nAC\n+\n!!\n".getBytes(java.nio.charset.StandardCharsets.UTF_8));}byte[] raw=Files.readAllBytes(gzip);raw[raw.length-8]^=1;Files.write(gzip,raw);assertThrows(IOException.class,()->{try(var lines=new HicProIo.Lines(gzip,capacity(),true,()->{})){while(lines.next()!=null){}}});Path invalid=temporary.resolve("invalid");Files.write(invalid,new byte[]{(byte)0xc3,0x28,10});assertThrows(IOException.class,()->{try(var lines=new HicProIo.Lines(invalid,capacity(),false,()->{})){lines.next();}});
    }
    static SAMRecord mapped(String name,boolean first,boolean reverse,int start){var header=new SAMFileHeader();header.addSequence(new SAMSequenceRecord("chr1",1000));var record=new SAMRecord(header);record.setReadName(name);record.setReadPairedFlag(true);record.setFirstOfPairFlag(first);record.setSecondOfPairFlag(!first);record.setReadNegativeStrandFlag(reverse);record.setReferenceIndex(0);record.setAlignmentStart(start);record.setCigarString("10M");record.setReadString("ACGTACGTAC");record.setBaseQualityString("!!!!!!!!!!");record.setMappingQuality(first?30:40);return record;}
    static SAMRecord unmapped(String name,boolean first){var record=new SAMRecord(new SAMFileHeader());record.setReadName(name);record.setReadPairedFlag(true);record.setFirstOfPairFlag(first);record.setSecondOfPairFlag(!first);record.setReadUnmappedFlag(true);return record;}
    static HicProRequest.Science dnase()throws Exception{var m=HicProRequestTest.science();m.put("protocol","DNASE");m.put("ligation_site","");for(String k:List.of("min_fragment_size","max_fragment_size","min_insert_size","max_insert_size"))m.put(k,null);return HicProRequest.science(m);}
    @Test void sourceJoinDoesNotRewriteOriginalNamesOrFivePrimeTieOrdering()throws Exception{
        var a=mapped("same/1",true,false,10);var b=mapped("same/2",false,true,1);var result=HicProData.classify(a,b,null,dnase());assertTrue(result.row().startsWith("same/2\tchr1\t10\t-\tchr1\t10\t+\tNA\tNA\tNA\t40\t30\t"));assertEquals("same/1",a.getReadName());assertEquals("same/2",b.getReadName());
    }
    @Test void singletonAndDoubleUnmappedKeepOriginalSourceOmissions()throws Exception{
        var a=mapped("x/1",true,false,10);var b=unmapped("x/2",false);var r=HicProData.classify(a,b,null,dnase());assertEquals("x/1\tchr1\t10\t+\t*\t*\t*\t*\t*\t*\t30\t*",r.row());assertNull(HicProData.classify(unmapped("x/1",true),b,null,dnase()).row());
    }
    @Test void originalBamJoinAndAdjacentMateFlagsAreRequired()throws Exception{
        var a=mapped("x/1",true,false,10);var b=mapped("y/2",false,true,1);assertThrows(IOException.class,()->HicProData.classify(a,b,null,dnase()));b.setReadName("x/2");b.setFirstOfPairFlag(true);assertThrows(IOException.class,()->HicProData.classify(a,b,null,dnase()));
    }
}
