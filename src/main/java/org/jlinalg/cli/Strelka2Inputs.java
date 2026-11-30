/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.cram.ref.CRAMReferenceSource;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import htsjdk.samtools.seekablestream.SeekableFileStream;
import java.io.*;
import java.nio.file.*;
import java.security.*;
import java.util.*;
import org.jlinalg.sequence.FastaIndexes;

/** Complete BAM/CRAM/reference and indexed mapped-record population checks.
 * CRAM obtains bases only from the explicitly supplied literal local FASTA.
 * No URI, alias, remote MD5 service, reference cache or conversion is consulted.
 */
final class Strelka2Inputs {
    private Strelka2Inputs() { }
    static String format(Path file)throws IOException {
        byte[] magic;try(var in=Files.newInputStream(file)){magic=in.readNBytes(6);}
        if(magic.length>=4&&Arrays.equals(Arrays.copyOf(magic,4),new byte[]{'C','R','A','M'})) {
            if(magic.length<6)throw new IOException("Truncated original CRAM header");
            if(!((magic[4]==2&&magic[5]==1)||(magic[4]==3&&magic[5]==0)))
                throw new NextflowProcess.Unavailable("Original Strelka2.9.10 profile requires CRAM2.1/3.0; supply a separately qualified original format workflow, never convert implicitly");
            return "CRAM";
        }
        if(magic.length>0&&magic[0]=='@')throw new NextflowProcess.Unavailable("Original Strelka2 somatic workflow requires BAM/CRAM; SAM conversion is a separate explicit workflow");
        if(magic.length<4||(magic[0]&255)!=31||(magic[1]&255)!=139)throw new IOException("Invalid original BAM/CRAM signature");
        try(var in=new htsjdk.samtools.util.BlockCompressedInputStream(file.toFile())) {
            if(!Arrays.equals(in.readNBytes(4),new byte[]{'B','A','M',1}))throw new IOException("BGZF input is not original BAM");
        }catch(RuntimeException bad){throw new IOException("Malformed original BGZF BAM",bad);}
        return "BAM";
    }
    static SAMSequenceDictionary reference(Path fasta,Path fai)throws IOException {
        FastaIndexes.validate(fasta,fai);var dictionary=new SAMSequenceDictionary();
        for(var sequence:FastaIndexes.build(fasta)) {
            if(sequence.getSize()>Integer.MAX_VALUE)throw new IOException("Reference contig exceeds original alignment coordinate capacity");
            dictionary.addSequence(new SAMSequenceRecord(sequence.getContig(),(int)sequence.getSize()));
        }
        if(dictionary.isEmpty())throw new IOException("Original complete FASTA has no contigs");
        return dictionary;
    }
    private static void dictionary(SAMSequenceDictionary supplied,SAMSequenceDictionary expected)throws IOException {
        if(supplied==null||supplied.size()!=expected.size())throw new IOException("Complete alignment/reference dictionary population differs");
        for(int i=0;i<expected.size();i++) {
            var a=supplied.getSequence(i);var b=expected.getSequence(i);
            if(!a.getSequenceName().equals(b.getSequenceName())||a.getSequenceLength()!=b.getSequenceLength())throw new IOException("Literal complete alignment/reference contig names, lengths or order differ");
        }
    }
    static final class LocalReference implements CRAMReferenceSource,AutoCloseable {
        private final IndexedFastaSequenceFile fasta;
        private final SAMSequenceDictionary dictionary;
        private final long maximumContigBases;
        LocalReference(Path path,SAMSequenceDictionary dictionary,long maximumContigBases)throws IOException {
            if(maximumContigBases<1)throw new IllegalArgumentException("Positive complete contig capacity required");
            this.fasta=new IndexedFastaSequenceFile(path);this.dictionary=dictionary;this.maximumContigBases=maximumContigBases;
        }
        private SAMSequenceRecord sequence(SAMSequenceRecord requested) {
            var actual=dictionary.getSequence(requested.getSequenceName());
            if(actual==null||actual.getSequenceLength()!=requested.getSequenceLength())throw new IllegalArgumentException("CRAM requests a different literal reference contig; no alias/remote fallback");
            if(actual.getSequenceLength()>maximumContigBases)throw new IllegalArgumentException("Complete CRAM reference contig exceeds explicit native capacity; no partial contig admitted");
            return actual;
        }
        private static byte[] uppercase(byte[] bases) {
            // CRAM reference MD5 and decoding use uppercase sequence bases, as the
            // format defines; this does not rewrite FASTA bytes or contig names.
            for(int i=0;i<bases.length;i++)if(bases[i]>='a'&&bases[i]<='z')bases[i]=(byte)(bases[i]-32);
            return bases;
        }
        void verifyDeclaredMd5(SAMSequenceRecord requested,Runnable cancellation)throws IOException {
            String supplied=requested.getAttribute(SAMSequenceRecord.MD5_TAG);if(supplied==null)return;
            sequence(requested);if(!supplied.matches("[A-Fa-f0-9]{32}"))throw new IOException("Malformed declared original reference M5 checksum");
            MessageDigest md5;try{md5=MessageDigest.getInstance("MD5");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}
            for(long start=1;start<=requested.getSequenceLength();start+=1048576L) {
                cancellation.run();long end=Math.min((long)requested.getSequenceLength(),start+1048575L);
                md5.update(uppercase(fasta.getSubsequenceAt(requested.getSequenceName(),start,end).getBases()));
            }
            if(!HexFormat.of().formatHex(md5.digest()).equalsIgnoreCase(supplied))throw new IOException("Declared original alignment M5 differs from explicit complete literal FASTA; no reference fallback");
        }
        @Override public synchronized byte[] getReferenceBases(SAMSequenceRecord requested,boolean tryNameVariants) {
            sequence(requested);return uppercase(fasta.getSequence(requested.getSequenceName()).getBases());
        }
        @Override public synchronized byte[] getReferenceBasesByRegion(SAMSequenceRecord requested,int zeroBasedStart,int length) {
            var actual=sequence(requested);
            if(zeroBasedStart<0||length<1||zeroBasedStart>=actual.getSequenceLength())throw new IllegalArgumentException("Invalid original CRAM reference region");
            long end=Math.min((long)actual.getSequenceLength(),Math.addExact((long)zeroBasedStart,length));
            return uppercase(fasta.getSubsequenceAt(requested.getSequenceName(),zeroBasedStart+1L,end).getBases());
        }
        @Override public void close()throws IOException {fasta.close();}
    }
    private static MessageDigest digest(){try{return MessageDigest.getInstance("SHA-256");}catch(NoSuchAlgorithmException impossible){throw new AssertionError(impossible);}}
    static Map<String,Object> alignment(Path file,Path index,String declaredFormat,String sample,
            Path fasta,SAMSequenceDictionary reference,long maximumRecords,long maximumContigBases,Runnable cancellation)throws IOException {
        if(maximumRecords<0||maximumContigBases<1)throw new IllegalArgumentException("Nonnegative remaining record capacity and positive whole-contig capacity required");
        String actualFormat=format(file);if(!actualFormat.equals(declaredFormat))throw new IOException("Declared BAM/CRAM format differs from actual original bytes");
        var factory=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT).setUseAsyncIo(false)
                .enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS,SamReaderFactory.Option.DONT_MEMORY_MAP_INDEX);
        // Own both seekable streams even when an upstream lazy index constructor
        // fails before assigning its internal index. This also closes invalid
        // input handles reliably on Windows; the malformed index remains refused.
        try(var local=new LocalReference(fasta,reference,maximumContigBases);
                var dataStream=new SeekableFileStream(file.toFile());var indexStream=new SeekableFileStream(index.toFile())) {
            factory.referenceSource(local);
            try(var reader=factory.open(SamInputResource.of(dataStream).index(indexStream))) {
                var header=reader.getFileHeader();dictionary(header.getSequenceDictionary(),reference);
                long verifiedMd5=0;var missingMd5=new ArrayList<String>();
                for(var contig:header.getSequenceDictionary().getSequences()) {
                    if(contig.getAttribute(SAMSequenceRecord.MD5_TAG)==null)missingMd5.add(contig.getSequenceName());
                    else {local.verifyDeclaredMd5(contig,cancellation);verifiedMd5++;}
                }
                if(header.getSortOrder()!=SAMFileHeader.SortOrder.coordinate||!reader.hasIndex())throw new IOException("Original BAM/CRAM needs coordinate sort and its complete explicit index");
                var reportedSamples=new TreeSet<String>();long groupsWithoutSample=0;
                for(var rg:header.getReadGroups()) {
                    if(rg.getSample()==null)groupsWithoutSample++;
                    else {reportedSamples.add(rg.getSample());if(!sample.equals(rg.getSample()))throw new IOException("Available original read-group sample differs from declared literal sample");}
                }
                var expected=new LinkedHashMap<String,MessageDigest>();var counts=new TreeMap<String,Long>();
                for(var contig:reference.getSequences()){expected.put(contig.getSequenceName(),digest());counts.put(contig.getSequenceName(),0L);}
                long records=0,mapped=0,unmapped=0,recordsWithoutRg=0,recordsWithoutSm=0;
                try(var iterator=reader.iterator()){while(iterator.hasNext()) {
                    cancellation.run();if(records==maximumRecords)throw new IOException("Complete original alignment exceeds record capacity; no prefix admitted");
                    var record=iterator.next();records++;
                    var rg=record.getReadGroup();
                    if(rg==null){recordsWithoutRg++;recordsWithoutSm++;}
                    else if(rg.getSample()==null)recordsWithoutSm++;
                    else if(!sample.equals(rg.getSample()))throw new IOException("Available original record read-group sample differs from the declared literal sample");
                    if(record.getReadUnmappedFlag()){unmapped++;continue;}
                    var contig=reference.getSequence(record.getReferenceName());
                    if(contig==null||record.getAlignmentStart()<1||record.getAlignmentEnd()>contig.getSequenceLength())throw new IOException("Original mapped interval falls outside literal reference");
                    expected.get(contig.getSequenceName()).update(record.getSAMString().getBytes(java.nio.charset.StandardCharsets.UTF_8));counts.merge(contig.getSequenceName(),1L,Math::addExact);mapped++;
                }}
                for(var contig:reference.getSequences()) {
                    cancellation.run();var observed=digest();long count=0;
                    try(var query=reader.queryOverlapping(contig.getSequenceName(),1,contig.getSequenceLength())) {while(query.hasNext()) {
                        cancellation.run();var record=query.next();if(record.getReadUnmappedFlag())continue;
                        if(++count>maximumRecords)throw new IOException("Complete indexed mapped-record query exceeds capacity");
                        observed.update(record.getSAMString().getBytes(java.nio.charset.StandardCharsets.UTF_8));
                    }}
                    if(count!=counts.get(contig.getSequenceName())||!Arrays.equals(observed.digest(),expected.get(contig.getSequenceName()).digest()))throw new IOException("Original index does not reproduce complete ordered mapped-record population: "+contig.getSequenceName());
                }
                return Map.ofEntries(Map.entry("sample",sample),Map.entry("format",actualFormat),Map.entry("records",records),Map.entry("mapped_records",mapped),Map.entry("unmapped_records",unmapped),
                        Map.entry("all_original_records_scanned",true),Map.entry("complete_per_contig_mapped_index_population_verified",true),
                        Map.entry("reference_lookup","explicit_literal_local_FASTA_only"),Map.entry("every_possible_subinterval_index_proven",false),
                        Map.entry("declared_reference_M5_checksums_verified",verifiedMd5),Map.entry("reference_contigs_without_M5_identity_unassessed",List.copyOf(missingMd5)),
                        Map.entry("reported_header_sample_labels",List.copyOf(reportedSamples)),Map.entry("read_groups_without_SM",groupsWithoutSample),
                        Map.entry("records_without_RG",recordsWithoutRg),Map.entry("records_without_available_SM_evidence",recordsWithoutSm),
                        Map.entry("missing_sample_metadata_not_invented",true));
            }
        }catch(RuntimeException bad){throw new IOException("Complete original alignment/CRC/sample/reference/index contract refused; preserve all bytes and diagnose",bad);}
    }
}
