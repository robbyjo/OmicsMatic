/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class WhatsHapAlignmentsTest {
    @TempDir Path temporary;
    private int number;
    private static WhatsHapAlignments.Limits limits(long count){return new WhatsHapAlignments.Limits(count,100,100,1000000,1000000);}
    private static SAMFileHeader header(boolean groups){var h=new SAMFileHeader();h.setSequenceDictionary(new SAMSequenceDictionary(List.of(new SAMSequenceRecord("chr1",500))));if(groups){var g=new SAMReadGroupRecord("RG");g.setSample("literal sample");h.addReadGroup(g);}return h;}
    private static SAMRecord read(SAMFileHeader h,String name,int position,boolean groups){var r=new SAMRecord(h);r.setReadName(name);r.setReadString("AAAAAAAAAA");r.setBaseQualityString("IIIIIIIIII");r.setReferenceName("chr1");r.setAlignmentStart(position);r.setMappingQuality(60);r.setCigarString("10M");if(groups)r.setAttribute("RG","RG");return r;}
    private Path bam(SAMFileHeader header,List<SAMRecord> rows)throws IOException {
        Path file=temporary.resolve("bam-"+(number++)+".bam");try(var writer=new SAMFileWriterFactory().makeBAMWriter(header,true,file)){for(var row:rows)writer.addAlignment(row);}
        try(var reader=SamReaderFactory.makeDefault().enable(SamReaderFactory.Option.INCLUDE_SOURCE_IN_RECORDS).open(file)){BAMIndexer.createIndex(reader,file.resolveSibling(file.getFileName()+".bai"));}return file;
    }
    private Path index(Path file){return file.resolveSibling(file.getFileName()+".bai");}
    private WhatsHapAlignments.Inspection inspect(Path file)throws IOException{return WhatsHapAlignments.inspect(file,index(file),null,null,limits(1000),()->{});}
    private WhatsHapAlignments.TagComparison compare(Path before,Path after,boolean supplementary)throws IOException{return WhatsHapAlignments.compareTagged(before,after,null,null,limits(1000),supplementary,()->{});}
    @Test void originalUnknownSortMetadataAndMissingRGRemainUnassessed()throws Exception {
        var h=header(false);Path file=bam(h,List.of(read(h,"original",1,false)));var result=inspect(file);assertEquals(1,result.records());assertEquals(1,result.recordsWithoutRG());assertEquals(1,result.recordsWithoutSM());assertTrue(result.reportedSamples().isEmpty());assertFalse(result.declaredCoordinateSort());assertTrue(result.completePerContigMappedIndexPopulationsVerified());
    }
    @Test void literalSampleMetadataAndWholeMappedIndexAreVerified()throws Exception {
        var h=header(true);h.setSortOrder(SAMFileHeader.SortOrder.coordinate);Path file=bam(h,List.of(read(h,"a",1,true),read(h,"b",20,true)));var result=inspect(file);assertEquals(List.of("literal sample"),result.reportedSamples());assertEquals(2,result.mappedRecordsBySample().get("literal sample"));assertEquals(List.of("chr1"),result.referenceM5Unassessed());assertEquals(0,result.verifiedReferenceM5());
    }
    @Test void wholeCapacityRejectsLateRecordsWithoutReturningAPrefix()throws Exception {
        var h=header(false);Path file=bam(h,List.of(read(h,"a",1,false),read(h,"b",20,false)));assertThrows(IOException.class,()->WhatsHapAlignments.inspect(file,index(file),null,null,limits(1),()->{}));
    }
    @Test void haplotagMayChangeOnlyMappedPhaseTagsAndKeepsUnmappedLegacyTags()throws Exception {
        var h=header(true);var first=read(h,"a",1,true);var second=first.deepCopy();second.setAttribute("HP",1);second.setAttribute("PS",1);second.setAttribute("PC",20);
        var unmapped=new SAMRecord(h);unmapped.setReadName("unmapped");unmapped.setReadUnmappedFlag(true);unmapped.setReadString("A");unmapped.setBaseQualityString("I");unmapped.setAttribute("HP",99);unmapped.setAttribute("PS",0);
        Path before=bam(h,List.of(first,unmapped));Path after=bam(h,List.of(second,unmapped.deepCopy()));var result=compare(before,after,false);assertEquals(2,result.records());assertEquals(1,result.primaryTagged());assertEquals(1,result.unmodifiedUnmapped());
    }
    @Test void lateCoreSequenceOrNonPhaseTagMutationIsRefused()throws Exception {
        var h=header(false);var first=read(h,"a",1,false);var second=read(h,"b",20,false);Path before=bam(h,List.of(first,second));
        var changed=second.deepCopy();changed.setReadString("CAAAAAAAAA");Path output=bam(h,List.of(first.deepCopy(),changed));assertThrows(IOException.class,()->compare(before,output,false));
        changed=second.deepCopy();changed.setAttribute("ZZ","unexpected");Path tagOutput=bam(h,List.of(first.deepCopy(),changed));assertThrows(IOException.class,()->compare(before,tagOutput,false));
    }
    @Test void trailingSpacesInNonPhaseTagsRemainLiteral()throws Exception {
        var h=header(false);var first=read(h,"a",1,false);first.setAttribute("ZZ","literal ");var changed=first.deepCopy();changed.setAttribute("ZZ","literal");Path before=bam(h,List.of(first)),after=bam(h,List.of(changed));assertThrows(IOException.class,()->compare(before,after,false));
    }
    @Test void unmappedPhaseTagsAreNotSilentlyCleared()throws Exception {
        var h=header(false);var input=new SAMRecord(h);input.setReadName("unmapped");input.setReadUnmappedFlag(true);input.setReadString("A");input.setBaseQualityString("I");input.setAttribute("HP",1);var output=input.deepCopy();output.setAttribute("HP",null);Path before=bam(h,List.of(input)),after=bam(h,List.of(output));assertThrows(IOException.class,()->compare(before,after,false));
    }
    @Test void malformedHaplotypeConfidenceAndOrphanTagsAreRefused()throws Exception {
        var h=header(false);var input=read(h,"a",1,false);Path before=bam(h,List.of(input));
        for(Object hp:List.of(3,1.5f,"1")){var output=input.deepCopy();output.setAttribute("HP",hp);output.setAttribute("PS",1);Path after=bam(h,List.of(output));assertThrows(IOException.class,()->compare(before,after,false));}
        var orphan=input.deepCopy();orphan.setAttribute("PS",1);Path after=bam(h,List.of(orphan));assertThrows(IOException.class,()->compare(before,after,false));
    }
    @Test void supplementaryAssignmentsRequireTheDeclaredSourceOption()throws Exception {
        var h=header(false);var input=read(h,"supplementary",1,false);input.setSupplementaryAlignmentFlag(true);var output=input.deepCopy();output.setAttribute("HP",2);output.setAttribute("PS",-1);Path before=bam(h,List.of(input)),after=bam(h,List.of(output));assertThrows(IOException.class,()->compare(before,after,false));assertEquals(1,compare(before,after,true).supplementaryTagged());
    }
    @Test void truncatedBamAndWrongIndexDoNotAdmitCompletePopulations()throws Exception {
        var h=header(false);Path file=bam(h,List.of(read(h,"a",1,false)));byte[] original=Files.readAllBytes(file);Files.write(file,Arrays.copyOf(original,original.length-1));assertThrows(IOException.class,()->inspect(file));Files.write(file,original);Files.write(index(file),new byte[]{1,2,3});assertThrows(IOException.class,()->inspect(file));
    }
    @Test void changedReadGroupSampleAndShorterOutputAreRefused()throws Exception {
        var h=header(true);var input=read(h,"a",1,true);Path before=bam(h,List.of(input));var other=h.clone();other.getReadGroup("RG").setSample("renamed");var output=input.deepCopy();output.setHeader(other);Path renamed=bam(other,List.of(output));assertThrows(IOException.class,()->compare(before,renamed,false));Path empty=bam(h,List.of());assertThrows(IOException.class,()->compare(before,empty,false));
    }
    @Test void completeLocalReferenceCramRejectsMissingAndDuplicatePhysicalEof()throws Exception {
        Path fasta=temporary.resolve("reference.fa");Files.writeString(fasta,">chr1\n"+"A".repeat(500)+"\n");htsjdk.samtools.reference.FastaSequenceIndexCreator.create(fasta,true);var reference=Strelka2Inputs.reference(fasta,Path.of(fasta+".fai"));
        var h=header(true);h.setSortOrder(SAMFileHeader.SortOrder.coordinate);Path cram=temporary.resolve("whole.cram");try(var writer=new SAMFileWriterFactory().setCreateIndex(true).makeCRAMWriter(h,true,cram,fasta)){writer.addAlignment(read(h,"original",1,true));}
        Path index=SamFiles.findIndex(cram);assertNotNull(index);var result=WhatsHapAlignments.inspect(cram,index,fasta,reference,limits(100),()->{});assertEquals(1,result.records());assertTrue(result.format().startsWith("CRAM3"));
        byte[] original=Files.readAllBytes(cram);Files.write(cram,Arrays.copyOf(original,original.length-1));assertThrows(IOException.class,()->WhatsHapAlignments.inspect(cram,index,fasta,reference,limits(100),()->{}));
        Files.write(cram,original);try(var buffer=new java.io.ByteArrayOutputStream()){htsjdk.samtools.cram.build.CramIO.writeCramEOF(htsjdk.samtools.cram.common.CramVersions.CRAM_v3,buffer);Files.write(cram,buffer.toByteArray(),StandardOpenOption.APPEND);}assertThrows(IOException.class,()->WhatsHapAlignments.inspect(cram,index,fasta,reference,limits(100),()->{}));
    }
    @Test void sourceUnmappedMappingAnnotationsRemainLiteralWhileOtherErrorsRemainInvalid() {
        var h=header(false);var r=WhatsHapAlignments.SOURCE_RECORDS.createSAMRecord(h);r.setReadName("original");r.setReadUnmappedFlag(true);r.setReadString("A");r.setBaseQualityString("I");r.setMappingQuality(60);r.setAlignmentStart(20);r.setMateAlignmentStart(30);
        assertNull(r.isValid());assertTrue(WhatsHapAlignments.nonstandardUnmappedAnnotations(r));assertEquals(60,r.getMappingQuality());assertEquals(20,r.getAlignmentStart());assertEquals(30,r.getMateAlignmentStart());
        r.setBaseQualityString("II");assertNotNull(r.isValid());assertTrue(r.isValid().stream().anyMatch(e->e.getType()==SAMValidationError.Type.MISMATCH_READ_LENGTH_AND_QUALS_LENGTH));
    }
    @Test void mappedRecordsDoNotReceiveUnmappedSourceExceptions() {
        var r=WhatsHapAlignments.SOURCE_RECORDS.createSAMRecord(header(false));r.setReadName("mapped-without-reference");r.setReadString("A");r.setBaseQualityString("I");r.setMappingQuality(60);r.setAlignmentStart(20);r.setMateAlignmentStart(30);
        assertFalse(r.getReadUnmappedFlag());assertFalse(WhatsHapAlignments.nonstandardUnmappedAnnotations(r));assertNotNull(r.isValid());
        for(var error:r.isValid())assertFalse(WhatsHapAlignments.sourceUnmappedAnnotation(r,error));
    }
}
