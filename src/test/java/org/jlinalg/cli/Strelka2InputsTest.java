/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import htsjdk.samtools.*;
import htsjdk.samtools.seekablestream.SeekableFileStream;
import java.nio.file.*;
import java.io.IOException;
import java.util.*;
import org.jlinalg.sequence.FastaIndexes;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Strelka2InputsTest {
    @TempDir Path temp;
    Path fasta()throws Exception {
        Path p=temp.resolve("reference.fa");Files.writeString(p,">chr1\n"+"ACGT".repeat(60)+"\n");
        FastaIndexes.build(p).write(temp.resolve("reference.fa.fai"));return p;
    }
    SAMFileHeader header(String sample) {
        var h=new SAMFileHeader();h.setSortOrder(SAMFileHeader.SortOrder.coordinate);h.addSequence(new SAMSequenceRecord("chr1",240));
        var rg=new SAMReadGroupRecord("library");rg.setSample(sample);rg.setPlatform("ILLUMINA");h.addReadGroup(rg);return h;
    }
    Path bam(String sample)throws Exception {
        Path p=temp.resolve("original.bam");var h=header(sample);
        try(var w=new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(h,true,p)) {
            for(int i=0;i<3;i++) {
                var r=new SAMRecord(h);r.setReadName("read"+i);r.setReferenceName("chr1");r.setAlignmentStart(1+40*i);
                r.setReadString("ACGT".repeat(8));r.setBaseQualityString("I".repeat(32));r.setCigarString("32M");r.setMappingQuality(60);r.setAttribute("RG","library");w.addAlignment(r);
            }
            var r=new SAMRecord(h);r.setReadName("unmapped");r.setReadUnmappedFlag(true);r.setReadString("ACGT");r.setBaseQualityString("IIII");r.setAttribute("RG","library");w.addAlignment(r);
        }
        return p;
    }
    Path cram(Path bam,Path fasta)throws Exception {
        return cram(bam,fasta,true);
    }
    Path cram(Path bam,Path fasta,boolean declareReferenceChecksum)throws Exception {
        Path p=temp.resolve("original.cram");
        var strategy=new htsjdk.samtools.cram.structure.CRAMEncodingStrategy().setCramVersion(new htsjdk.samtools.cram.common.CRAMVersion(3,0));
        try(var reader=SamReaderFactory.makeDefault().open(bam)) {
            var h=reader.getFileHeader().clone();
            if(declareReferenceChecksum)h.getSequence(0).setAttribute("M5",HexFormat.of().formatHex(java.security.MessageDigest.getInstance("MD5").digest("ACGT".repeat(60).getBytes(java.nio.charset.StandardCharsets.US_ASCII))));
            try(var writer=new SAMFileWriterFactory().setCRAMEncodingStrategy(strategy).makeCRAMWriter(h,true,p,fasta)) {
                for(var r:reader){var copy=r.deepCopy();copy.setHeader(h);writer.addAlignment(copy);}
            }
        }
        try(var in=new SeekableFileStream(p.toFile());var out=Files.newOutputStream(temp.resolve("original.cram.crai"))){CRAMCRAIIndexer.writeIndex(in,out);}
        return p;
    }
    Map<String,Object> inspect(Path input,Path index,Path fasta,String format,String sample,long capacity)throws Exception {
        var dictionary=Strelka2Inputs.reference(fasta,Path.of(fasta+".fai"));
        return Strelka2Inputs.alignment(input,index,format,sample,fasta,dictionary,capacity,1000,()->{});
    }
    @Test void scansEntireBamIncludingUnmappedRecordsAndIndexPopulation()throws Exception {
        var f=fasta();var b=bam("SAMPLE");var r=inspect(b,temp.resolve("original.bai"),f,"BAM","SAMPLE",4);
        assertEquals(4L,r.get("records"));assertEquals(3L,r.get("mapped_records"));assertEquals(1L,r.get("unmapped_records"));
        assertEquals(true,r.get("complete_per_contig_mapped_index_population_verified"));
        assertEquals(false,r.get("every_possible_subinterval_index_proven"));
    }
    @Test void fullCramUsesExplicitLocalReferenceAndCrai()throws Exception {
        var f=fasta();var b=bam("SAMPLE");var c=cram(b,f);var r=inspect(c,temp.resolve("original.cram.crai"),f,"CRAM","SAMPLE",4);
        assertEquals(4L,r.get("records"));assertEquals("CRAM",r.get("format"));assertEquals("explicit_literal_local_FASTA_only",r.get("reference_lookup"));
    }
    @Test void cramRefusesWrongActualReferenceBases()throws Exception {
        var f=fasta();var b=bam("SAMPLE");var c=cram(b,f);String original=Files.readString(f);Files.writeString(f,original.replace("ACGT","TCGT"));
        assertThrows(IOException.class,()->inspect(c,temp.resolve("original.cram.crai"),f,"CRAM","SAMPLE",4));
    }
    @Test void noContigAliasOrRemoteReferenceFallback()throws Exception {
        var f=fasta();var d=Strelka2Inputs.reference(f,Path.of(f+".fai"));
        try(var local=new Strelka2Inputs.LocalReference(f,d,1000)) {
            assertThrows(IllegalArgumentException.class,()->local.getReferenceBases(new SAMSequenceRecord("1",240),true));
            assertThrows(IllegalArgumentException.class,()->local.getReferenceBases(new SAMSequenceRecord("chr1",241),true));
            assertArrayEquals("CGTA".getBytes(java.nio.charset.StandardCharsets.US_ASCII),local.getReferenceBasesByRegion(d.getSequence(0),1,4));
        }
    }
    @Test void badOriginalIndexCannotAdmitWholePopulation()throws Exception {
        var f=fasta();var b=bam("SAMPLE");var idx=temp.resolve("original.bai");Files.write(idx,new byte[]{1,2,3,4});
        assertThrows(IOException.class,()->inspect(b,idx,f,"BAM","SAMPLE",4));
    }
    @Test void capacityRefusesFullCohortWithoutPrefixResult()throws Exception {
        var f=fasta();var b=bam("SAMPLE");assertThrows(IOException.class,()->inspect(b,temp.resolve("original.bai"),f,"BAM","SAMPLE",3));
    }
    @Test void sampleIdentityAndDeclaredFormatCannotBeRepaired()throws Exception {
        var f=fasta();var b=bam("SAMPLE");assertThrows(IOException.class,()->inspect(b,temp.resolve("original.bai"),f,"BAM","OTHER",4));
        assertThrows(IOException.class,()->inspect(b,temp.resolve("original.bai"),f,"CRAM","SAMPLE",4));
    }
    @Test void staleReferenceGeometryIsRefused()throws Exception {
        var f=fasta();Files.writeString(Path.of(f+".fai"),"chr1\t240\t7\t240\t241\n");
        assertThrows(IOException.class,()->Strelka2Inputs.reference(f,Path.of(f+".fai")));
    }
    @Test void samAndUnqualifiedCramEditionSkipBeforeDecoding()throws Exception {
        var sam=temp.resolve("reads.sam");Files.writeString(sam,"@HD\tVN:1.6\n");assertThrows(NextflowProcess.Unavailable.class,()->Strelka2Inputs.format(sam));
        var cram=temp.resolve("new.cram");Files.write(cram,new byte[]{'C','R','A','M',3,1});assertThrows(NextflowProcess.Unavailable.class,()->Strelka2Inputs.format(cram));
    }
    @Test void malformedBamAndTruncatedCramAreInvalid()throws Exception {
        var b=temp.resolve("bad.bam");Files.write(b,new byte[]{31,(byte)139,0,0,0,0});assertThrows(IOException.class,()->Strelka2Inputs.format(b));
        var c=temp.resolve("truncated.cram");Files.write(c,new byte[]{'C','R','A','M'});assertThrows(IOException.class,()->Strelka2Inputs.format(c));
    }
    @Test void completeReferenceContigCapacityIsEnforced()throws Exception {
        var f=fasta();var d=Strelka2Inputs.reference(f,Path.of(f+".fai"));
        try(var local=new Strelka2Inputs.LocalReference(f,d,239)){assertThrows(IllegalArgumentException.class,()->local.getReferenceBases(d.getSequence(0),false));}
    }
    @Test void declaredReferenceM5MustMatchWholeLocalContig()throws Exception {
        var f=fasta();var d=Strelka2Inputs.reference(f,Path.of(f+".fai"));var bad=new SAMSequenceRecord("chr1",240);bad.setAttribute("M5","0".repeat(32));
        try(var local=new Strelka2Inputs.LocalReference(f,d,1000)){assertThrows(IOException.class,()->local.verifyDeclaredMd5(bad,()->{}));}
    }
    @Test void missingReferenceIdentityIsExplicitlyUnassessed()throws Exception {
        var f=fasta();var b=bam("SAMPLE");var c=cram(b,f,false);var r=inspect(c,temp.resolve("original.cram.crai"),f,"CRAM","SAMPLE",4);
        assertEquals(0L,r.get("declared_reference_M5_checksums_verified"));assertEquals(List.of("chr1"),r.get("reference_contigs_without_M5_identity_unassessed"));
    }
    @Test void zeroRemainingCapacityAcceptsOnlyACompleteEmptyAlignment()throws Exception {
        var f=fasta();var b=bam("SAMPLE");assertThrows(IOException.class,()->inspect(b,temp.resolve("original.bai"),f,"BAM","SAMPLE",0));
        var empty=temp.resolve("empty.bam");new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header("SAMPLE"),true,empty).close();
        assertEquals(0L,inspect(empty,temp.resolve("empty.bai"),f,"BAM","SAMPLE",0).get("records"));
    }
    Path missingRgBam(boolean includeHeaderGroup)throws Exception {
        var h=header("SAMPLE");if(!includeHeaderGroup)h.setReadGroups(List.of());Path p=temp.resolve(includeHeaderGroup?"missing-record-rg.bam":"missing-all-rg.bam");
        try(var writer=new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(h,true,p)) {
            var r=new SAMRecord(h);r.setReadName("original-no-RG");r.setReferenceName("chr1");r.setAlignmentStart(1);r.setCigarString("32M");r.setReadString("ACGT".repeat(8));r.setBaseQualityString("I".repeat(32));r.setMappingQuality(60);writer.addAlignment(r);
        }return p;
    }
    @Test void originalRecordsWithoutRgArePreservedWithHeaderAndUnavailableEvidence()throws Exception {
        var f=fasta();var b=missingRgBam(true);var r=inspect(b,temp.resolve("missing-record-rg.bai"),f,"BAM","SAMPLE",1);
        assertEquals(1L,r.get("records_without_RG"));assertEquals(1L,r.get("records_without_available_SM_evidence"));assertEquals(List.of("SAMPLE"),r.get("reported_header_sample_labels"));assertEquals(true,r.get("missing_sample_metadata_not_invented"));
    }
    @Test void absentHeaderAndRecordSampleMetadataIsNotInvented()throws Exception {
        var f=fasta();var b=missingRgBam(false);var r=inspect(b,temp.resolve("missing-all-rg.bai"),f,"BAM","explicit-user-label",1);
        assertEquals(1L,r.get("records"));assertEquals(List.of(),r.get("reported_header_sample_labels"));assertEquals(1L,r.get("records_without_available_SM_evidence"));
    }
}
