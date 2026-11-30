/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMSequenceDictionary;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import htsjdk.samtools.util.GZIIndex;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.*;
import java.nio.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Complete original local FASTA/index and genetic-map preflight, without inferred assemblies. */
final class GlimpseReference {
    private GlimpseReference() { }
    record Reference(Path original,Path plain,SAMSequenceDictionary dictionary,boolean decodedCopy) { }
    record Alleles(long checked,long mismatches) { }
    static Reference fasta(GlimpseRequest.Fasta source,Path plain,GlimpseRequest.Limits limits,Runnable check)throws IOException {
        boolean compressed=source.format().equals("FASTA_BGZF");Path local=source.file();
        if(compressed) {
            long size=Files.size(source.gzi());if(size<8||(size-8)%16!=0)throw new IOException("Original complete GZI framing/byte population differs");
            long count;
            try(var in=Files.newInputStream(source.gzi())) { count=ByteBuffer.wrap(in.readNBytes(8)).order(ByteOrder.LITTLE_ENDIAN).getLong(); }
            if(count<0||count!=(size-8)/16||count>limits.retainedBytes()/128||count>Runtime.getRuntime().maxMemory()/512)
                throw new IOException("Original complete GZI count or retained capacity differs");
            verifyGzi(source.file(),GZIIndex.loadIndex(source.gzi()),limits,check);
            WhatsHapTransport.decoded(source.file(),plain,Math.min(limits.fileBytes(),limits.decodedBytes()),check);
            Files.copy(source.fai(),Path.of(plain+".fai"));local=plain;
        }
        check.run();SAMSequenceDictionary dictionary=Strelka2Inputs.reference(local,compressed?Path.of(plain+".fai"):source.fai());
        return new Reference(source.file(),local,dictionary,compressed);
    }
    private static void verifyGzi(Path source,GZIIndex index,GlimpseRequest.Limits limits,Runnable check)throws IOException {
        if(BlockCompressedInputStream.checkTermination(source)!=BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)
            throw new IOException("Original BGZF FASTA requires its complete terminator block");
        var entries=index.getIndexEntries();int entry=0;long decoded=0;byte[] block=new byte[65536];
        try(var in=new BlockCompressedInputStream(source.toFile())) {
            in.setCheckCrcs(true);
            while(true) {
                check.run();int available=in.available();long compressed=in.getFilePointer()>>>16;
                if(available==0) {
                    // Some writers also index the empty terminal block; it has no sequence payload.
                    if(entry<entries.size()&&entries.get(entry).getCompressedOffset()==compressed&&entries.get(entry).getUncompressedOffset()==decoded)entry++;
                    break;
                }
                if(compressed!=0) {
                    if(entry>=entries.size()||entries.get(entry).getCompressedOffset()!=compressed||entries.get(entry).getUncompressedOffset()!=decoded)
                        throw new IOException("Original GZI does not index every complete original FASTA BGZF block");
                    entry++;
                }
                int read=in.read(block,0,available);
                if(read!=available||decoded>limits.decodedBytes()-read)throw new IOException("Whole original BGZF FASTA exceeds decoded capacity");
                decoded+=read;
            }
        }
        if(entry!=entries.size())throw new IOException("Original GZI contains offsets outside the complete original FASTA block population");
    }
    static long map(Path source,GlimpseRequest.Limits limits,Runnable check)throws IOException {
        var textLimits=new MinimacVcf.Limits(1,1,1,limits.fileBytes(),Math.min(1000000000000L,limits.decodedBytes()),Math.min(16777216,limits.lineCharacters()),limits.fileBytes(),1);
        long rows=0,previous=-1;double previousCm=Double.NEGATIVE_INFINITY;
        try(var lines=new MinimacVcf.Lines(source,textLimits)) {
            String header=lines.next();if(header==null||header.trim().split("\\s+").length!=3)throw new IOException("Original genetic map requires its three-column header");
            for(String line;(line=lines.next())!=null;) {
                check.run();String[] f=line.trim().split("\\s+");if(f.length!=3)throw new IOException("Original complete genetic map row must have three columns");
                long position;double cm;
                try { position=Long.parseLong(f[0]);cm=Double.parseDouble(f[2]); }
                catch(NumberFormatException invalid) { throw new IOException("Invalid original map base-pair/cM value",invalid); }
                if(position<0||position<previous||!Double.isFinite(cm)||cm<previousCm)throw new IOException("Original map positions/cM are nonfinite or decrease; no sorting or value repair");
                previous=position;previousCm=cm;rows++;
            }
        }
        if(rows<2)throw new IOException("Original genetic map needs at least two complete positions");return rows;
    }
    static Alleles alleles(GlimpseRequest.Variants variants,GlimpseRequest.Task task,Reference fasta,Path mismatchReport,
                           GlimpseRequest.Limits limits,Runnable check)throws IOException {
        long[] counts={0,0};
        try(var reference=new IndexedFastaSequenceFile(fasta.plain());var out=Files.newBufferedWriter(mismatchReport,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW)) {
            out.write("contig\tposition\tREF\treference_bases\n");
            GlimpseVariants.read(variants,limits,new GlimpseVariants.Visitor() {
                @Override public void header(GlimpseVariants.Header header) { }
                @Override public void row(GlimpseVariants.Row row)throws IOException {
                    if(!row.contig.equals(task.contig()))return;check.run();counts[0]++;
                    var contig=fasta.dictionary().getSequence(row.contig);long end=(long)row.position+row.reference.length()-1;
                    if(contig==null||end>contig.getSequenceLength())throw new IOException("Declared REF interval is absent from the supplied literal local FASTA; no contig alias or assembly inference");
                    String actual=new String(reference.getSubsequenceAt(row.contig,row.position,end).getBases(),StandardCharsets.US_ASCII);
                    if(!actual.equalsIgnoreCase(row.reference)) {
                        if(++counts[1]>limits.reportRows())throw new IOException("Complete REF mismatch report exceeds report_rows; no mismatch prefix retained as success");
                        out.write(row.contig+"\t"+row.position+"\t"+row.reference+"\t"+actual+"\n");
                    }
                }
            },check);
        }
        if(counts[1]>0&&task.allelePolicy()==GlimpseRequest.AllelePolicy.REQUIRE_MATCH)
            throw new IOException("Original variant REF differs from explicit FASTA at "+counts[1]+" rows; mismatch report retained; no allele repair");
        return new Alleles(counts[0],counts[1]);
    }
}
