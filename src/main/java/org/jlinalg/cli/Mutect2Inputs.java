/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import htsjdk.samtools.*;
import htsjdk.samtools.util.BufferedLineReader;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import org.jlinalg.sequence.FastaIndexes;

/** Entire literal reference/BAM scans and independent mapped-index population checks. */
final class Mutect2Inputs {
    private Mutect2Inputs() { }
    static void requireBam(Path bam)throws IOException {
        byte[] magic;try(var in=Files.newInputStream(bam)){magic=in.readNBytes(4);}
        if(Arrays.equals(magic,new byte[]{'C','R','A','M'})||magic.length>0&&magic[0]=='@')throw new NextflowProcess.Unavailable("This scoped Mutect2 profile requires actual BGZF BAM. SAM/CRAM need a separately qualified explicit format/reference workflow; no conversion or remote CRAM reference lookup is performed");
        if(magic.length<4||(magic[0]&255)!=31||(magic[1]&255)!=139)throw new IOException("Invalid original BGZF BAM signature");
        try(var in=new htsjdk.samtools.util.BlockCompressedInputStream(bam.toFile())) {
            byte[] decoded=in.readNBytes(4);if(!Arrays.equals(decoded,new byte[]{'B','A','M',1}))throw new IOException("BGZF input does not contain original BAM bytes");
        }catch(RuntimeException bad){throw new IOException("Malformed original BGZF BAM; preserve input and diagnose before NEW analysis",bad);}
    }
    static SAMSequenceDictionary reference(Path fasta,Path fai,Path dict)throws IOException {
        FastaIndexes.validate(fasta,fai);var actual=new SAMSequenceDictionary();
        for(var entry:FastaIndexes.build(fasta)) {
            if(entry.getSize()>Integer.MAX_VALUE)throw new IOException("GATK/BAM contig coordinate capacity exceeded");
            actual.addSequence(new SAMSequenceRecord(entry.getContig(),(int)entry.getSize()));
        }
        try(var lines=new BufferedLineReader(Files.newInputStream(dict))) {
            var decoded=new SAMTextHeaderCodec().decode(lines,dict.toString()).getSequenceDictionary();dictionary(decoded,actual);
        }
        return actual;
    }
    private static void dictionary(SAMSequenceDictionary supplied,SAMSequenceDictionary reference)throws IOException {
        if(supplied==null||supplied.size()!=reference.size())throw new IOException("Complete BAM/FASTA dictionary population differs");
        for(int i=0;i<reference.size();i++) {
            var a=supplied.getSequence(i);var b=reference.getSequence(i);
            if(!a.getSequenceName().equals(b.getSequenceName())||a.getSequenceLength()!=b.getSequenceLength())throw new IOException("BAM/FASTA dictionary names/lengths/order differ");
        }
    }
    private static MessageDigest digest() {try{return MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}}
    static Map<String,Object> bam(Path bam,String sample,SAMSequenceDictionary reference,long maximum,Runnable cancellation)throws IOException {
        requireBam(bam);
        var factory=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT)
                .enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS,SamReaderFactory.Option.DONT_MEMORY_MAP_INDEX);
        try(var reader=factory.open(bam)) {
            var header=reader.getFileHeader();dictionary(header.getSequenceDictionary(),reference);
            if(header.getSortOrder()!=SAMFileHeader.SortOrder.coordinate||!reader.hasIndex())throw new IOException("Original Mutect2 BAM needs coordinate sort and its complete explicit index");
            if(header.getReadGroups().isEmpty())throw new IOException("Original Mutect2 BAM requires read groups and literal sample identity");
            for(var rg:header.getReadGroups())if(!sample.equals(rg.getSample()))throw new IOException("Every input read group must retain the explicitly declared single biological sample");
            var expected=new LinkedHashMap<String,MessageDigest>();var counts=new TreeMap<String,Long>();
            for(var sequence:reference.getSequences()){expected.put(sequence.getSequenceName(),digest());counts.put(sequence.getSequenceName(),0L);}
            long records=0,mapped=0,unmapped=0;SAMRecord previous=null;var order=new SAMRecordCoordinateComparator();
            try(var iterator=reader.iterator()) {while(iterator.hasNext()) {
                cancellation.run();if(records==maximum)throw new IOException("Entire original Mutect2 BAM record capacity exceeded; no subset admitted");
                var record=iterator.next();records++;
                if(record.getReadGroup()==null||!sample.equals(record.getReadGroup().getSample()))throw new IOException("Original BAM record has absent/unknown sample read group");
                if(previous!=null&&order.fileOrderCompare(previous,record)>0)throw new IOException("Actual BAM records are not coordinate ordered");previous=record;
                if(record.getReadUnmappedFlag())unmapped++;
                else {
                    var sequence=reference.getSequence(record.getReferenceName());
                    if(sequence==null||record.getAlignmentStart()<1||record.getAlignmentEnd()>sequence.getSequenceLength())throw new IOException("Mapped BAM interval is outside the full literal reference");
                    expected.get(sequence.getSequenceName()).update(record.getSAMString().getBytes(StandardCharsets.UTF_8));counts.merge(sequence.getSequenceName(),1L,Math::addExact);mapped++;
                }
            }}
            for(var sequence:reference.getSequences()) {
                var observed=digest();long count=0;
                try(var query=reader.queryOverlapping(sequence.getSequenceName(),1,sequence.getSequenceLength())) {while(query.hasNext()) {
                    cancellation.run();var record=query.next();if(record.getReadUnmappedFlag())continue;
                    if(++count>maximum)throw new IOException("Complete original indexed mapped-read population exceeds capacity");
                    observed.update(record.getSAMString().getBytes(StandardCharsets.UTF_8));
                }}
                if(count!=counts.get(sequence.getSequenceName())||!Arrays.equals(observed.digest(),expected.get(sequence.getSequenceName()).digest()))throw new IOException("Original BAM index does not reproduce every ordered mapped record: "+sequence.getSequenceName());
            }
            return Map.of("sample",sample,"records",records,"mapped_records",mapped,"unmapped_records",unmapped,
                    "mapped_index_population_verified",true,"all_original_records_scanned",true,"reference_contigs",reference.size());
        }catch(RuntimeException error){throw new IOException("Mutect2 complete BAM/CRC/read-group/index contract refused; preserve originals and diagnose",error);}
    }
}
