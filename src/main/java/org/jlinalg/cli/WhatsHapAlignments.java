/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.cram.build.CramIO;
import htsjdk.samtools.cram.io.CountingInputStream;
import htsjdk.samtools.cram.structure.Container;
import htsjdk.samtools.seekablestream.SeekableFileStream;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.*;
import java.nio.ByteBuffer;
import java.nio.channels.FileChannel;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;

/** Native whole alignment/index and source haplotag passthrough contracts.
 * Actual sort order is checked independently of optional SO metadata. Missing
 * RG/SM evidence remains counted, never invented or treated as biological absence.
 * Reference M5 certifies only a supplied declaration; donor identity is unproven.
 */
final class WhatsHapAlignments {
    private WhatsHapAlignments() { }
    record Limits(long records,int contigs,int readGroups,long headerCharacters,long maximumContigBases) {
        Limits {if(records<0||contigs<1||readGroups<0||headerCharacters<1||maximumContigBases<1)throw new IllegalArgumentException("Invalid complete WhatsHap alignment capacities");}
    }
    record Inspection(String format,long records,long mapped,long unmapped,long recordsWithoutRG,
            long recordsWithoutSM,List<String> reportedSamples,Map<String,Long> mappedRecordsBySample,
            List<String> referenceM5Unassessed,long verifiedReferenceM5,boolean declaredCoordinateSort,
            boolean completePerContigMappedIndexPopulationsVerified,String orderedRecordsSha256,
            long unmappedRecordsWithNonstandardMappingFields) {
        Inspection {reportedSamples=List.copyOf(reportedSamples);mappedRecordsBySample=Map.copyOf(mappedRecordsBySample);referenceM5Unassessed=List.copyOf(referenceM5Unassessed);}
    }
    record TagComparison(long records,long mapped,long unmodifiedUnmapped,long primaryTagged,
            long supplementaryTagged,long primaryUntagged,String unchangedCoreAndNonPhaseTagsSha256) { }
    // Original htslib/WhatsHap copies unmapped reads with their existing mapping
    // annotations. The upstream unmapped fixture retains all three below. Keep
    // strict parsing, CRC, header and every other SAM validation error; never
    // zero/rewrite these annotations or switch the reader to lenient mode.
    static boolean sourceUnmappedAnnotation(SAMRecord row,SAMValidationError error) {
        if(!row.getReadUnmappedFlag())return false;
        return switch(error.getType()) {
            case INVALID_MAPPING_QUALITY -> row.getMappingQuality()!=0;
            case INVALID_ALIGNMENT_START -> row.getReferenceIndex()==SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX&&row.getAlignmentStart()!=SAMRecord.NO_ALIGNMENT_START;
            case INVALID_UNALIGNED_MATE_START -> row.getMateReferenceIndex()==SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX&&row.getMateAlignmentStart()!=SAMRecord.NO_ALIGNMENT_START;
            default -> false;
        };
    }
    static boolean nonstandardUnmappedAnnotations(SAMRecord row) {
        return row.getReadUnmappedFlag()&&(row.getMappingQuality()!=0
            ||row.getReferenceIndex()==SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX&&row.getAlignmentStart()!=SAMRecord.NO_ALIGNMENT_START
            ||row.getMateReferenceIndex()==SAMRecord.NO_ALIGNMENT_REFERENCE_INDEX&&row.getMateAlignmentStart()!=SAMRecord.NO_ALIGNMENT_START);
    }
    private static List<SAMValidationError> sourceValidation(SAMRecord row,List<SAMValidationError> errors) {
        if(errors==null)return null;var retained=new ArrayList<SAMValidationError>();
        for(var error:errors)if(!sourceUnmappedAnnotation(row,error))retained.add(error);
        return retained.isEmpty()?null:retained;
    }
    private static final class SourceRecord extends SAMRecord {
        private static final long serialVersionUID=1L;
        SourceRecord(SAMFileHeader header){super(header);}
        @Override public List<SAMValidationError> isValid(boolean firstOnly){return sourceValidation(this,super.isValid(false));}
    }
    private static final class SourceBamRecord extends BAMRecord {
        private static final long serialVersionUID=1L;
        SourceBamRecord(SAMFileHeader h,int ref,int start,short name,short mapq,int bin,int cigar,int flags,int length,int mate,int mateStart,int insert,byte[] data){super(h,ref,start,name,mapq,bin,cigar,flags,length,mate,mateStart,insert,data);}
        @Override public List<SAMValidationError> isValid(boolean firstOnly){return sourceValidation(this,super.isValid(false));}
    }
    static final SAMRecordFactory SOURCE_RECORDS=new SAMRecordFactory(){
        @Override public SAMRecord createSAMRecord(SAMFileHeader h){return new SourceRecord(h);}
        @Override public BAMRecord createBAMRecord(SAMFileHeader h,int ref,int start,short name,short mapq,int bin,int cigar,int flags,int length,int mate,int mateStart,int insert,byte[] data){return new SourceBamRecord(h,ref,start,name,mapq,bin,cigar,flags,length,mate,mateStart,insert,data);}
    };
    private static MessageDigest digest(){try{return MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}}
    private static String canonical(SAMRecord row,boolean maskMappedPhaseTags) {
        String raw=row.getSAMString();if(raw.endsWith("\n"))raw=raw.substring(0,raw.length()-1);if(raw.endsWith("\r"))raw=raw.substring(0,raw.length()-1);String[] fields=raw.split("\t",-1);var tags=new ArrayList<String>();
        for(int i=11;i<fields.length;i++)if(!maskMappedPhaseTags||row.getReadUnmappedFlag()||!(fields[i].startsWith("HP:")||fields[i].startsWith("PC:")||fields[i].startsWith("PS:")))tags.add(fields[i]);
        Collections.sort(tags);return String.join("\t",Arrays.copyOf(fields,11))+"\t"+String.join("\t",tags)+"\n";
    }
    private static List<String> biologicalHeader(SAMFileHeader header) {
        return header.getSAMString().lines().filter(s->s.startsWith("@SQ\t")||s.startsWith("@RG\t")).map(s->{var fields=new ArrayList<>(Arrays.asList(s.split("\t",-1)));String kind=fields.remove(0);Collections.sort(fields);return kind+"\t"+String.join("\t",fields);}).toList();
    }
    private static String format(Path path,Runnable check)throws IOException {
        byte[] prefix;try(var input=Files.newInputStream(path)){prefix=input.readNBytes(6);}
        if(prefix.length>=4&&Arrays.equals(Arrays.copyOf(prefix,4),new byte[]{'C','R','A','M'})) {
            try(var raw=new CountingInputStream(new BufferedInputStream(Files.newInputStream(path)))) {
                var header=CramIO.readCramHeader(raw);var version=header.getCRAMVersion();long originalSize=Files.size(path);
                if(!Set.of("2.1","3.0","3.1").contains(version.toString()))throw new NextflowProcess.Unavailable("CRAM edition is not qualified for the selected WhatsHap native decoder: "+version);
                Container.readSAMFileHeaderContainer(version,raw,path.toString());
                for(;;) {
                    check.run();long offset=raw.getCount();if(offset>=originalSize)throw new IOException("Complete original CRAM lacks its EOF container");var container=new Container(version,raw,offset);
                    if(raw.getCount()>originalSize)throw new IOException("Original CRAM changed during native framing scan");
                    if(container.isEOF()) {
                        var expected=new ByteArrayOutputStream();CramIO.writeCramEOF(version,expected);byte[] marker=expected.toByteArray();
                        if(offset!=originalSize-marker.length)throw new IOException("Original CRAM has a truncated EOF or bytes after its first EOF container");
                        try(var channel=FileChannel.open(path,StandardOpenOption.READ)){channel.position(offset);var bytes=ByteBuffer.allocate(marker.length);while(bytes.hasRemaining())if(channel.read(bytes)<0)throw new EOFException("Truncated complete CRAM EOF marker");if(!Arrays.equals(marker,bytes.array()))throw new IOException("Original CRAM EOF marker differs");}
                        return "CRAM"+version;
                    }
                }
            }catch(SAMException bad){throw new IOException("Original complete CRAM framing/CRC failed",bad);}
        }
        if(BlockCompressedInputStream.checkTermination(path)!=BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)throw new IOException("Whole original BAM requires its complete BGZF terminator");
        try(var raw=new BlockCompressedInputStream(path.toFile())){raw.setCheckCrcs(true);if(!Arrays.equals(raw.readNBytes(4),new byte[]{'B','A','M',1}))throw new IOException("Original alignment is not BAM/qualified CRAM");}
        return "BAM";
    }
    private static final class Opened implements AutoCloseable {
        private final SeekableFileStream data,index;private final Strelka2Inputs.LocalReference local;private final SamReader reader;
        Opened(Path file,Path indexFile,Path fasta,SAMSequenceDictionary reference,Limits limits)throws IOException {
            data=new SeekableFileStream(file.toFile());SeekableFileStream openedIndex=null;Strelka2Inputs.LocalReference openedReference=null;
            try {
                var factory=SamReaderFactory.makeDefault().samRecordFactory(SOURCE_RECORDS).validationStringency(ValidationStringency.STRICT).setUseAsyncIo(false).enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS,SamReaderFactory.Option.DONT_MEMORY_MAP_INDEX);
                if(fasta!=null){if(reference==null)throw new IOException("Explicit local FASTA dictionary required");openedReference=new Strelka2Inputs.LocalReference(fasta,reference,limits.maximumContigBases);factory.referenceSource(openedReference);}
                var resource=SamInputResource.of(data);if(indexFile!=null){openedIndex=new SeekableFileStream(indexFile.toFile());resource.index(openedIndex);}reader=factory.open(resource);
                local=openedReference;index=openedIndex;
            }catch(IOException|RuntimeException failure){try{data.close();}catch(IOException closing){failure.addSuppressed(closing);}if(openedIndex!=null)try{openedIndex.close();}catch(IOException closing){failure.addSuppressed(closing);}if(openedReference!=null)try{openedReference.close();}catch(IOException closing){failure.addSuppressed(closing);}throw failure;}
        }
        @Override public void close()throws IOException{try{reader.close();}finally{try{data.close();}finally{try{if(index!=null)index.close();}finally{if(local!=null)local.close();}}}}
    }
    private static void header(SAMFileHeader header,SAMSequenceDictionary reference,Limits limits)throws IOException {
        if(header.getSequenceDictionary().size()>limits.contigs||header.getReadGroups().size()>limits.readGroups||header.getSAMString().length()>limits.headerCharacters)throw new IOException("Whole alignment header/dictionary exceeds declared native capacity");
        if(reference!=null)for(var seq:header.getSequenceDictionary().getSequences()){var expected=reference.getSequence(seq.getSequenceName());if(expected==null||seq.getSequenceLength()!=expected.getSequenceLength())throw new IOException("Literal alignment/reference contig name or length differs");}
    }
    static Inspection inspect(Path file,Path index,Path fasta,SAMSequenceDictionary reference,Limits limits,Runnable check)throws IOException {
        if(index==null)throw new IOException("Require the complete explicit original alignment index");String format=format(file,check);if(format.startsWith("CRAM")&&fasta==null)throw new NextflowProcess.Unavailable("CRAM requires an explicit complete local FASTA; remote/cache reference lookup is not admitted");
        try(var opened=new Opened(file,index,fasta,reference,limits)) {
            var reader=opened.reader;var h=reader.getFileHeader();header(h,reference,limits);if(!reader.hasIndex())throw new IOException("Original alignment lacks an admitted complete index");
            var samples=new TreeSet<String>();for(var group:h.getReadGroups())if(group.getSample()!=null)samples.add(group.getSample());
            var missingM5=new ArrayList<String>();long verifiedM5=0;
            for(var sequence:h.getSequenceDictionary().getSequences())if(sequence.getAttribute(SAMSequenceRecord.MD5_TAG)==null||opened.local==null)missingM5.add(sequence.getSequenceName());else{opened.local.verifyDeclaredMd5(sequence,check);verifiedM5++;}
            var counts=new LinkedHashMap<String,Long>();var hashes=new LinkedHashMap<String,MessageDigest>();for(var sequence:h.getSequenceDictionary().getSequences()){counts.put(sequence.getSequenceName(),0L);hashes.put(sequence.getSequenceName(),digest());}
            long records=0,mapped=0,unmapped=0,noRG=0,noSM=0,sourceUnmapped=0;var bySample=new TreeMap<String,Long>();var all=digest();SAMRecord previous=null;var order=new SAMRecordCoordinateComparator();
            try(var iterator=reader.iterator()){while(iterator.hasNext()) {
                check.run();if(records==limits.records)throw new IOException("Complete original alignment record capacity exceeded; no prefix admitted");var record=iterator.next();records++;
                if(previous!=null&&order.fileOrderCompare(previous,record)>0)throw new IOException("Actual original alignment coordinates decrease");previous=record;
                var rg=record.getReadGroup();if(rg==null)noRG++;if(rg==null||rg.getSample()==null)noSM++;
                byte[] row=canonical(record,false).getBytes(StandardCharsets.UTF_8);all.update(row);
                if(record.getReadUnmappedFlag()){unmapped++;if(nonstandardUnmappedAnnotations(record))sourceUnmapped++;continue;}
                var sequence=h.getSequenceDictionary().getSequence(record.getReferenceName());if(sequence==null||record.getAlignmentStart()<1||record.getAlignmentEnd()>sequence.getSequenceLength())throw new IOException("Complete original mapped alignment lies outside its literal contig");
                mapped++;counts.merge(record.getReferenceName(),1L,Math::addExact);hashes.get(record.getReferenceName()).update(row);if(rg!=null&&rg.getSample()!=null)bySample.merge(rg.getSample(),1L,Math::addExact);
            }}
            for(var sequence:h.getSequenceDictionary().getSequences()) {
                check.run();long count=0;var hash=digest();try(var query=reader.queryOverlapping(sequence.getSequenceName(),1,sequence.getSequenceLength())){while(query.hasNext()){check.run();var record=query.next();if(record.getReadUnmappedFlag())continue;if(++count>limits.records)throw new IOException("Complete per-contig index query exceeds capacity");hash.update(canonical(record,false).getBytes(StandardCharsets.UTF_8));}}
                if(count!=counts.get(sequence.getSequenceName())||!Arrays.equals(hash.digest(),hashes.get(sequence.getSequenceName()).digest()))throw new IOException("Original index does not reproduce the complete ordered mapped contig population");
            }
            return new Inspection(format,records,mapped,unmapped,noRG,noSM,List.copyOf(samples),bySample,missingM5,verifiedM5,h.getSortOrder()==SAMFileHeader.SortOrder.coordinate,true,HexFormat.of().formatHex(all.digest()),sourceUnmapped);
        }catch(RuntimeException bad){throw new IOException("Complete native WhatsHap alignment/reference/index validation failed",bad);}
    }
    static TagComparison compareTagged(Path before,Path after,Path fasta,SAMSequenceDictionary reference,Limits limits,boolean tagSupplementary,Runnable check)throws IOException {
        String originalFormat=format(before,check);format(after,check);if(originalFormat.startsWith("CRAM")&&fasta==null)throw new NextflowProcess.Unavailable("Original CRAM needs its explicit local reference");
        try(var first=new Opened(before,null,fasta,reference,limits);var second=new Opened(after,null,fasta,reference,limits);var a=first.reader.iterator();var b=second.reader.iterator()) {
            header(first.reader.getFileHeader(),reference,limits);header(second.reader.getFileHeader(),reference,limits);
            if(!biologicalHeader(first.reader.getFileHeader()).equals(biologicalHeader(second.reader.getFileHeader())))throw new IOException("Haplotag changed literal complete SQ/RG metadata");
            long records=0,mapped=0,unmapped=0,tagged=0,supplementary=0,untagged=0;var hash=digest();
            for(;;) {
                check.run();boolean hasA=a.hasNext(),hasB=b.hasNext();if(!hasA||!hasB){if(hasA!=hasB)throw new IOException("Haplotag changed complete original alignment population");break;}
                if(records==limits.records)throw new IOException("Whole haplotag record capacity exceeded; no completed prefix");var input=a.next();var output=b.next();records++;
                String expected=canonical(input,true),actual=canonical(output,true);if(!expected.equals(actual))throw new IOException("Haplotag changed an ordered original alignment/core/non-phase field");hash.update(expected.getBytes(StandardCharsets.UTF_8));
                if(output.getReadUnmappedFlag()){unmapped++;continue;}mapped++;
                Object hp=output.getAttribute("HP"),ps=output.getAttribute("PS"),pc=output.getAttribute("PC");
                if(hp!=null) {
                    if(!(hp instanceof Byte||hp instanceof Short||hp instanceof Integer||hp instanceof Long)||((Number)hp).longValue()<1||((Number)hp).longValue()>2||!(ps instanceof Byte||ps instanceof Short||ps instanceof Integer||ps instanceof Long)||output.isSecondaryAlignment()||output.getSupplementaryAlignmentFlag()&&!tagSupplementary)throw new IOException("Original diploid haplotag HP/PS or secondary/supplementary assignment policy differs");
                    if(pc!=null&&(!(pc instanceof Byte||pc instanceof Short||pc instanceof Integer||pc instanceof Long)||((Number)pc).longValue()<0))throw new IOException("Original haplotag confidence is not a nonnegative integer");
                    if(output.getSupplementaryAlignmentFlag())supplementary++;else tagged++;
                }else{if(ps!=null||pc!=null)throw new IOException("Unassigned original mapped read has orphan PS/PC tags");if(!output.isSecondaryOrSupplementary())untagged++;}
            }
            return new TagComparison(records,mapped,unmapped,tagged,supplementary,untagged,HexFormat.of().formatHex(hash.digest()));
        }catch(RuntimeException bad){throw new IOException("Whole native original haplotag passthrough contract failed",bad);}
    }
}
