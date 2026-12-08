/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.omics.RiboWaltzOffsets.Read;

/** Normalized transcript coordinates from reusable TSVs or transcript-aligned BAMs. */
final class RibowaltzInput {
    record Transcript(int utr5, int cds, int utr3) {
        int start() { return stop()==0 ? 0 : utr5+1; }
        int stop() { return utr5+cds; }
        boolean frameEligible() { return utr5>0 && cds>0 && cds%3==0 && utr3>0; }
    }
    interface Consumer { void accept(Read read) throws IOException; }
    final Map<String,Transcript> annotation;
    private final Path reads;
    private final Map<String,Path> bams = new LinkedHashMap<>();
    private final int indel;
    private final String separator;
    private final Map<String,Object> manifest;
    long conflictingCds;

    RibowaltzInput(Map<String,String> options, Map<String,Object> manifest, boolean needAnnotation) throws IOException {
        this.manifest = manifest;
        boolean bam = options.containsKey("bams");
        if (bam==options.containsKey("reads")) throw new IOException("Supply exactly one of --reads or --bams");
        if (!bam && (options.containsKey("indel-threshold") || options.containsKey("refseq-sep")))
            throw new IOException("--indel-threshold and --refseq-sep apply to BAM input");
        indel = FollowupSupport.integer(options,"indel-threshold",5,0,Integer.MAX_VALUE);
        separator = options.get("refseq-sep");
        if (separator!=null && separator.isEmpty()) throw new IOException("--refseq-sep must be nonempty");
        annotation = needAnnotation || bam || options.containsKey("annotation")
            ? readAnnotation(SpageCli.input(options,"annotation",manifest)) : Map.of();
        if (!bam) {
            reads=SpageCli.input(options,"reads",manifest);
            return;
        }
        reads=null;
        Path list=SpageCli.input(options,"bams",manifest).toAbsolutePath();
        var hashes=new LinkedHashMap<String,String>();
        try (var t=new GwasE2gTsv(list,"sample","bam")) {
            while (t.next()) {
                String sample=id(t.get("sample"),t.line());
                Path path=list.getParent().resolve(t.get("bam")).normalize();
                if (bams.putIfAbsent(sample,path)!=null) throw new IOException("Duplicate BAM sample "+sample);
                hashes.put(sample,FollowupSupport.hash(path));
            }
        }
        if (bams.isEmpty()) throw new IOException("The BAM manifest has no samples");
        manifest.put("bam_sha256",hashes);
    }

    private static String id(String s,long line) throws IOException {
        if (s.isBlank() || !s.equals(s.strip())) throw new IOException("Blank or padded identifier on input line "+line);
        return s;
    }

    private static int integer(GwasE2gTsv t,String key) throws IOException {
        try { return Integer.parseInt(t.get(key)); }
        catch (NumberFormatException ex) { throw new IOException("Invalid integer "+key+" on line "+t.line()); }
    }

    private static Map<String,Transcript> readAnnotation(Path path) throws IOException {
        var result=new HashMap<String,Transcript>();
        try (var t=new GwasE2gTsv(path,"transcript","l_utr5","l_cds","l_utr3")) {
            while (t.next()) {
                String name=id(t.get("transcript"),t.line());
                var tx=new Transcript(integer(t,"l_utr5"),integer(t,"l_cds"),integer(t,"l_utr3"));
                if (tx.utr5()<0 || tx.cds()<0 || tx.utr3()<0 || (long)tx.utr5()+tx.cds()+tx.utr3()>Integer.MAX_VALUE)
                    throw new IOException("Invalid transcript lengths for "+name);
                if (result.putIfAbsent(name,tx)!=null) throw new IOException("Duplicate transcript in annotation: "+name);
            }
        }
        if (result.isEmpty()) throw new IOException("Annotation has no transcripts");
        return result;
    }

    void visit(Consumer consumer) throws IOException {
        if (reads!=null) {
            fromTable(consumer);
            return;
        }
        var counts=new LinkedHashMap<String,Object>();
        for (var entry:bams.entrySet()) {
            long total=0,unmapped=0,width=0,unannotated=0,negative=0,retained=0;
            var factory=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT);
            try (var reader=factory.open(entry.getValue().toFile())) {
                for (var record:reader) {
                    total++;
                    if (record.getReadUnmappedFlag()) {unmapped++;continue;}
                    var cigar=record.getCigar();
                    int span=cigar.getReferenceLength();
                    if (span<=0 || Math.abs((long)cigar.getReadLength()-span)>indel) {width++;continue;}
                    String name=record.getReferenceName();
                    if (separator!=null) {
                        int pos=name.indexOf(separator);
                        if (pos>=0) name=name.substring(0,pos);
                    }
                    var tx=annotation.get(name);
                    if (tx==null) {unannotated++;continue;}
                    if (record.getReadNegativeStrandFlag()) {negative++;continue;}
                    consumer.accept(new Read(entry.getKey(),name,record.getAlignmentStart(),record.getAlignmentEnd(),span,tx.start(),tx.stop()));
                    retained++;
                }
            }
            counts.put(entry.getKey(),Map.of("records",total,"unmapped",unmapped,"width_difference",width,
                "unknown_transcript",unannotated,"negative_strand",negative,"retained",retained));
            if (retained==0) throw new IOException("No eligible alignments for "+entry.getKey()+". Check transcript IDs, sense strand and indel threshold");
        }
        manifest.put("bam_records",counts);
    }

    private void fromTable(Consumer consumer) throws IOException {
        conflictingCds=0;
        try (var t=new GwasE2gTsv(reads,"sample","transcript","end5","end3","length","cds_start","cds_stop")) {
            while (t.next()) {
                String name=id(t.get("transcript"),t.line());
                var read=new Read(id(t.get("sample"),t.line()),name,integer(t,"end5"),integer(t,"end3"),
                    integer(t,"length"),integer(t,"cds_start"),integer(t,"cds_stop"));
                if (read.end5()<1 || read.end3()<read.end5() || (long)read.end3()-read.end5()+1!=read.length()
                        || read.cdsStart()<0 || read.cdsStop()<read.cdsStart() || (read.cdsStart()==0)!=(read.cdsStop()==0))
                    throw new IOException("Invalid 1-based inclusive transcript/CDS coordinates on read line "+t.line());
                var tx=annotation.get(name);
                if (tx!=null && (read.cdsStart()!=tx.start() || read.cdsStop()!=tx.stop()))
                    conflictingCds++;
                consumer.accept(read);
            }
        }
    }
}
