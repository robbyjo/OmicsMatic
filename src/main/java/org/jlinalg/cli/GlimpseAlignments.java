/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.cram.build.CramIO;
import htsjdk.samtools.cram.io.CountingInputStream;
import htsjdk.samtools.cram.structure.Container;
import htsjdk.samtools.seekablestream.SeekableFileStream;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.*;
import java.nio.*;
import java.nio.channels.FileChannel;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.*;
import java.util.*;

/** Whole original alignment and index populations, with strictly local CRAM references. */
final class GlimpseAlignments {
    private GlimpseAlignments() { }
    record Report(String format,long records,long mapped,long unmapped,long recordsWithoutRg,long recordsWithoutSm,long unmappedNonstandardAnnotations,
                  Set<String> reportedSamples,Map<String,Long> mappedByContig,long verifiedM5,Set<String> usedContigsWithoutM5,boolean complete) {
        Report { reportedSamples=Set.copyOf(reportedSamples);mappedByContig=Map.copyOf(mappedByContig);usedContigsWithoutM5=Set.copyOf(usedContigsWithoutM5); }
    }
    private static MessageDigest hash() { try { return MessageDigest.getInstance("SHA-256"); }catch(NoSuchAlgorithmException impossible) { throw new AssertionError(impossible); } }
    private static String format(Path path,Runnable check)throws IOException {
        byte[] prefix;try(var in=Files.newInputStream(path)) { prefix=in.readNBytes(6); }
        if(prefix.length>=4&&Arrays.equals(Arrays.copyOf(prefix,4),new byte[]{'C','R','A','M'})) {
            try(var raw=new CountingInputStream(new BufferedInputStream(Files.newInputStream(path)))) {
                var header=CramIO.readCramHeader(raw);var version=header.getCRAMVersion();
                if(!Set.of("2.1","3.0","3.1").contains(version.toString()))throw new NextflowProcess.Unavailable("CRAM edition is not qualified for native preflight: "+version+". Skip dependent analysis without implicit conversion");
                Container.readSAMFileHeaderContainer(version,raw,path.toString());long size=Files.size(path);
                while(true) {
                    check.run();long at=raw.getCount();if(at>=size)throw new IOException("Original complete CRAM lacks EOF");var container=new Container(version,raw,at);
                    if(container.isEOF()) {
                        var encoded=new ByteArrayOutputStream();CramIO.writeCramEOF(version,encoded);byte[] marker=encoded.toByteArray();
                        if(at!=size-marker.length)throw new IOException("Original CRAM has incomplete EOF or a suffix after EOF");
                        try(var channel=FileChannel.open(path,StandardOpenOption.READ)) { channel.position(at);var bytes=ByteBuffer.allocate(marker.length);while(bytes.hasRemaining())if(channel.read(bytes)<0)throw new EOFException("Truncated CRAM EOF");if(!Arrays.equals(bytes.array(),marker))throw new IOException("Original CRAM EOF differs"); }
                        return "CRAM"+version;
                    }
                }
            }
        }
        if(BlockCompressedInputStream.checkTermination(path)!=BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)throw new IOException("Original BAM lacks its complete BGZF terminator");
        try(var in=new BlockCompressedInputStream(path.toFile())) { in.setCheckCrcs(true);if(!Arrays.equals(in.readNBytes(4),new byte[]{'B','A','M',1}))throw new IOException("Declared original alignment is not BAM"); }
        return "BAM";
    }
    static Report inspect(GlimpseRequest.Alignment source,GlimpseReference.Reference fasta,String selectedContig,
                          GlimpseRequest.Limits limits,Runnable check)throws IOException {
        String format=format(source.file(),check);if(!format.startsWith(source.format()))throw new IOException("Declared alignment format differs from original bytes");
        if(format.equals("BAM")) {
            try(var raw=new BufferedInputStream(Files.newInputStream(source.index()))) {
                raw.mark(2);int a=raw.read(),b=raw.read();raw.reset();
                try(InputStream decoded=a==31&&b==139?new RepeatGzip(raw,check):raw) {
                    byte[] magic=decoded.readNBytes(4),expected=source.indexFormat().equals("BAI")?new byte[]{'B','A','I',1}:new byte[]{'C','S','I',1};
                    if(!Arrays.equals(magic,expected))throw new IOException("Declared original BAM index edition differs; no index relabeling");
                }
            }
        }
        boolean cram=format.startsWith("CRAM");if(cram&&fasta==null)throw new NextflowProcess.Unavailable("Original CRAM requires its complete explicitly supplied local FASTA; remote reference lookup is forbidden");
        long maximumContig=Math.min(Integer.MAX_VALUE,Math.min(limits.retainedBytes()/4,Runtime.getRuntime().maxMemory()/4));
        try(var local=cram?new Strelka2Inputs.LocalReference(fasta.plain(),fasta.dictionary(),maximumContig):null;
            var data=new SeekableFileStream(source.file().toFile());var index=new SeekableFileStream(source.index().toFile())) {
            var factory=SamReaderFactory.makeDefault().samRecordFactory(WhatsHapAlignments.SOURCE_RECORDS).validationStringency(ValidationStringency.STRICT).setUseAsyncIo(false)
                    .enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS,SamReaderFactory.Option.DONT_MEMORY_MAP_INDEX);
            if(cram)factory.referenceSource(local);
            try(var reader=factory.open(SamInputResource.of(data).index(index))) {
                var header=reader.getFileHeader();var dictionary=header.getSequenceDictionary();
                if(dictionary.size()>100000||header.getSAMString().length()>limits.headerCharacters())throw new IOException("Whole original alignment header exceeds capacity");
                if(dictionary.getSequence(selectedContig)==null||!reader.hasIndex())throw new IOException("Declared task contig or original alignment index missing; no alias/index replacement");
                var samples=new TreeSet<String>();for(var rg:header.getReadGroups())if(rg.getSample()!=null)samples.add(rg.getSample());
                var counts=new LinkedHashMap<String,Long>();var hashes=new LinkedHashMap<String,MessageDigest>();
                for(var sequence:dictionary.getSequences()) { counts.put(sequence.getSequenceName(),0L);hashes.put(sequence.getSequenceName(),hash()); }
                long records=0,mapped=0,unmapped=0,noRg=0,noSm=0,unmappedOdd=0,verified=0;var checkedM5=new HashSet<String>();var missingM5=new HashSet<String>();SAMRecord previous=null;var order=new SAMRecordCoordinateComparator();
                try(var iterator=reader.iterator()) { while(iterator.hasNext()) {
                    check.run();if(++records>limits.alignmentRecords())throw new IOException("Whole original alignment record capacity exceeded; no prefix admitted");var row=iterator.next();
                    if(previous!=null&&order.fileOrderCompare(previous,row)>0)throw new IOException("Actual original alignment coordinate order decreases");previous=row;
                    var rg=row.getReadGroup();if(rg==null)noRg++;if(rg==null||rg.getSample()==null)noSm++;
                    if(row.getReadUnmappedFlag()) { unmapped++;if(WhatsHapAlignments.nonstandardUnmappedAnnotations(row))unmappedOdd++;continue; }
                    var contig=dictionary.getSequence(row.getReferenceName());
                    if(contig==null||row.getAlignmentStart()<1||row.getAlignmentEnd()>contig.getSequenceLength())throw new IOException("Original mapped alignment lies outside its literal contig");
                    if(cram&&checkedM5.add(contig.getSequenceName())) {
                        if(contig.getAttribute(SAMSequenceRecord.MD5_TAG)==null)missingM5.add(contig.getSequenceName());else { local.verifyDeclaredMd5(contig,check);verified++; }
                    }
                    mapped++;counts.merge(contig.getSequenceName(),1L,Math::addExact);hashes.get(contig.getSequenceName()).update(row.getSAMString().getBytes(StandardCharsets.UTF_8));
                }}
                for(var contig:dictionary.getSequences()) {
                    check.run();long rows=0;var hash=hash();
                    try(var query=reader.queryOverlapping(contig.getSequenceName(),1,contig.getSequenceLength())) { while(query.hasNext()) {
                        check.run();var row=query.next();if(row.getReadUnmappedFlag())continue;if(++rows>limits.alignmentRecords())throw new IOException("Whole indexed alignment query exceeds capacity");hash.update(row.getSAMString().getBytes(StandardCharsets.UTF_8));
                    }}
                    if(rows!=counts.get(contig.getSequenceName())||!Arrays.equals(hash.digest(),hashes.get(contig.getSequenceName()).digest()))throw new IOException("Original alignment index does not reproduce the complete ordered mapped contig population");
                }
                return new Report(format,records,mapped,unmapped,noRg,noSm,unmappedOdd,samples,counts,verified,missingM5,true);
            }
        } catch(java.util.concurrent.CancellationException cancelled) { throw cancelled; }
        catch(RuntimeException invalid) { throw new IOException("Complete original GLIMPSE alignment/reference/index preflight failed; no remote reference or identifier repair",invalid); }
    }
}
