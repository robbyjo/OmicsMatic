/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import htsjdk.samtools.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BismarkBamsTest {
    @TempDir Path temp;
    SAMSequenceDictionary dictionary(boolean reverse){var entries=List.of(new SAMSequenceRecord("one",100),new SAMSequenceRecord("two",100));return new SAMSequenceDictionary(reverse?List.of(entries.get(1),entries.get(0)):entries);}
    Path bam(boolean reverse,String donor,String program)throws Exception {
        Path path=temp.resolve(UUID.randomUUID()+".bam");var header=new SAMFileHeader(dictionary(reverse));header.setSortOrder(SAMFileHeader.SortOrder.unsorted);var pg=new SAMProgramRecord("original");pg.setCommandLine(program);header.addProgramRecord(pg);
        if(donor!=null){var rg=new SAMReadGroupRecord("sourceRG");rg.setSample(donor);header.addReadGroup(rg);}
        try(var out=new SAMFileWriterFactory().makeBAMWriter(header,false,path)) {var read=new SAMRecord(header);read.setReadName("literal-read");read.setReadString("ACGT");read.setBaseQualityString("IIII");read.setReferenceName("one");read.setAlignmentStart(1);read.setCigarString("4M");read.setMappingQuality(60);if(donor!=null)read.setAttribute("RG","sourceRG");out.addAlignment(read);}
        return path;
    }
    @Test void sourceSqRgMustMatchWhileEveryDifferentPgHeaderIsRetained()throws Exception {
        var a=BismarkBams.inspect(bam(false,"donor","first command"),dictionary(false),1,()->{});var b=BismarkBams.inspect(bam(false,"donor","second command"),dictionary(false),1,()->{});
        assertDoesNotThrow(()->BismarkBams.identicalConcatHeaders(List.of(a,b)));assertEquals(a.canonicalRecordsSha256(),b.canonicalRecordsSha256());assertNotEquals(a.originalHeader(),b.originalHeader());
        var different=BismarkBams.inspect(bam(false,"other donor","third"),dictionary(false),1,()->{});assertThrows(IOException.class,()->BismarkBams.identicalConcatHeaders(List.of(a,different)));
    }
    @Test void orderedSqDifferenceCannotBeHiddenByIdenticalReferenceNamesAndLengths()throws Exception {
        var first=BismarkBams.inspect(bam(false,null,"first"),dictionary(false),1,()->{});var reverse=BismarkBams.inspect(bam(true,null,"second"),dictionary(false),1,()->{});assertThrows(IOException.class,()->BismarkBams.identicalConcatHeaders(List.of(first,reverse)));
    }
    @Test void completePopulationAndBamTerminatorAreRequired()throws Exception {
        Path source=bam(false,null,"original");assertThrows(IOException.class,()->BismarkBams.inspect(source,dictionary(false),0,()->{}));byte[] raw=Files.readAllBytes(source);Files.write(source,Arrays.copyOf(raw,raw.length-28));assertThrows(IOException.class,()->BismarkBams.inspect(source,dictionary(false),10,()->{}));
    }
}
