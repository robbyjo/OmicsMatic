/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.sequence.HornetAlleles;

final class HornetRemapExtract {
    static final Set<String> OPTIONS=Set.of("input","snp-dir","paired","phased","chrom","profile","out");
    static final String HELP="""
            hornet-remap extract --input IN.bam|sam --snp-dir DIR --out NEW
              [--paired false --phased false --chrom NAME --profile upstream|p007-single|p007-paired]
              Provide all.txt.gz (chrom,1-based position,ref,alt) or CHROM.snps.txt.gz (position,ref,alt).
              Retains original input.keep.bam, input.to.remap.bam and input.dropped.bam plus swapped FASTQ(s).
            """;
    private HornetRemapExtract() {}
    static void run(Map<String,String> opts,Path dir,Map<String,Object> manifest,List<String> warnings) throws IOException {
        Path input=Path.of(FollowupSupport.required(opts,"input"));
        if(!Files.isRegularFile(input)) throw new NoSuchFileException(input.toString());
        boolean paired=FollowupSupport.bool(opts,"paired",false),phased=FollowupSupport.bool(opts,"phased",false);
        String profile=opts.getOrDefault("profile","upstream"),chrom=opts.get("chrom");
        boolean studyPaired=profile.equals("p007-paired");
        if(!Set.of("upstream","p007-paired","p007-single").contains(profile)) throw new IOException("Unknown --profile "+profile);
        if(studyPaired&&!paired) throw new IOException("Use --paired true with the separate p007-paired script profile");
        if(phased&&!paired) throw new IOException("Single-read phased extraction is unsupported in the selected original source. Use unphased single reads or a true paired input");
        var sites=new HornetRemapSites(Path.of(FollowupSupport.required(opts,"snp-dir")),chrom,studyPaired);
        var totals=new TreeMap<String,Long>();
        var pending=List.of(new HashMap<String,SAMRecord>(),new HashMap<String,SAMRecord>());
        try(var reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(input);
            var keep=bam(reader,dir.resolve("input.keep.bam"));var remap=bam(reader,dir.resolve("input.to.remap.bam"));
            var dropped=bam(reader,dir.resolve("input.dropped.bam"));
            var firstOut=fastq(dir.resolve(paired?"input.remap.fq1.gz":"input.remap.fq.gz"));
            var secondOut=paired?fastq(dir.resolve("input.remap.fq2.gz")):null) {
            long serial=1;
            for(var row:reader) {
                count(totals,"input_records",1);
                if(studyPaired && row.getReadUnmappedFlag()) {count(totals,"skipped_unmapped_records",1);continue;}
                if(chrom!=null && !studyPaired && !chrom.equals(filterChromosome(reader.getFileHeader(),row))) {
                    count(totals,"skipped",1);continue;
                }
                count(totals,"total",1);
                SAMRecord first=row,second=null;
                if(paired) {
                    if((row.getFlags()&2)==0) {count(totals,"not_proper_pair",1);continue;}
                    int slot=(row.getFlags()&128)==0?0:1,other=(row.getFlags()&64)==0?0:1;
                    SAMRecord mate=pending.get(other).remove(row.getReadName());
                    if(mate==null) {
                        if(pending.get(slot).put(row.getReadName(),row)!=null) count(totals,"replaced_pending_records",1);
                        continue;
                    }
                    if(slot==other) throw new IOException("Malformed READ1/READ2 flags in matched proper-pair record "+row.getReadName());
                    first=slot==0?row:mate;second=slot==1?row:mate;
                    if(!first.getReferenceName().equals(second.getReferenceName())) count(totals,"cross_contig_pairs",1);
                }
                if(first.getCigarString().contains("P")||(second!=null&&second.getCigarString().contains("P")))
                    throw new IOException("Padded CIGAR is outside the supported pysam-aligned-base behavior. Use the unmodified original runtime for this input");
                var result=HornetRemapFragments.sequences(first,second,sites,phased,studyPaired);
                result.dispositions().forEach((key,value)->count(totals,key,value));
                var seqs=result.sequences();
                int alternatives=seqs.get(0).size()-1;
                var writer=alternatives<0?dropped:alternatives==0?keep:remap;
                writer.addAlignment(first);if(second!=null)writer.addAlignment(second);
                count(totals,alternatives<0?"dropped_records":alternatives==0?"keep_records":"to_remap_records",second==null?1:2);
                if(alternatives<=0) continue;
                int left=first.getAlignmentStart()-1,right=left;
                String last=first.getReferenceName();
                if(second!=null) {int pos=second.getAlignmentStart()-1;right=Math.max(left,pos);left=Math.min(left,pos);last=second.getReferenceName();}
                String name=serial+":"+last+":"+left+":"+right+":"+alternatives;
                writeFastq(firstOut,first,seqs.get(0),name,totals,studyPaired);
                if(second!=null) writeFastq(secondOut,second,seqs.get(1),name,totals,studyPaired);
                serial++;
                count(totals,"remap_fragments",1);count(totals,"fastq_groups",alternatives);
            }
            count(totals,"orphan_records",pending.get(0).size()+(long)pending.get(1).size());
        }
        if(totals.getOrDefault("orphan_records",0L)>0||totals.getOrDefault("not_proper_pair",0L)>0)
            warnings.add("The original paired workflow omits unmatched or improper mates from all three BAMs. Check extract-counts.tsv for these categories.");
        if(totals.containsKey("replaced_pending_records")) warnings.add("Repeated same-slot QNAMEs replaced pending records as in Hornet. Inspect secondary alignments and repeated names.");
        if(totals.containsKey("cross_contig_pairs")) warnings.add("Cross-contig proper pairs used the first mate's chromosome for allele lookup and the last mate's chromosome for generated FASTQ names, following Hornet.");
        if(totals.containsKey("missing_quality_fastq_records")) warnings.add("Original missing BAM quality became the literal FASTQ quality string None. Restore proper base qualities before downstream alignment.");
        if(!studyPaired && (totals.getOrDefault("total_snps",0L)==0 || (paired && totals.getOrDefault("total",0L)<2)))
            warnings.add("The original command divides by zero while printing percentages for this input. Native extract finished writing the records and reports raw counts.");
        if(sites.rows==0) warnings.add("No SNP rows remained in the selected source and chromosome scope. Inspect the chromosome names before interpreting kept reads.");
        try(var out=VariantScoreAnalysis.output(dir,"extract-counts.tsv","category","count")) {
            for(var item:totals.entrySet())out.printRecord(item.getKey(),item.getValue());
        }
        manifest.put("profile",profile);manifest.put("snp_input_sha256",sites.hashes);manifest.put("loaded_snp_rows",sites.rows);
        manifest.put("extract_counts",totals);
    }
    private static String filterChromosome(SAMFileHeader header,SAMRecord row) {
        // chroms[-1] in original Python selects the final reference for unmapped records.
        int i=row.getReferenceIndex();
        return i>=0?row.getReferenceName():header.getSequenceDictionary().isEmpty()?"*":header.getSequenceDictionary().getSequences().get(header.getSequenceDictionary().size()-1).getSequenceName();
    }
    private static SAMFileWriter bam(SamReader reader,Path path) {
        return new HornetRemapBamWriter(path,reader.getFileHeader());
    }
    private static BufferedWriter fastq(Path path) throws IOException {
        return new BufferedWriter(new OutputStreamWriter(new GZIPOutputStream(Files.newOutputStream(path)),StandardCharsets.US_ASCII));
    }
    private static void writeFastq(BufferedWriter out,SAMRecord read,List<String> sequences,String name,
                                   Map<String,Long> counts,boolean enforceQuality) throws IOException {
        String quality=read.getBaseQualityString();
        // The FASTQ encoding of one observed Phred 9 is also "*".
        if(read.getBaseQualities().length==0) {
            if(enforceQuality) throw new IOException("The P007 paired original requires base quality for every emitted sequence");
            quality="None";count(counts,"missing_quality_fastq_records",sequences.size()-1);
        }
        for(int i=1;i<sequences.size();i++) {
            String sequence=sequences.get(i);
            if(enforceQuality&&sequence.length()!=quality.length()) throw new IOException("P007 read sequence and quality lengths differ");
            out.write("@"+name+"\n");out.write(read.getReadNegativeStrandFlag()?HornetAlleles.reverseComplement(sequence):sequence);
            out.write("\n+"+name+"\n"+quality+"\n");
        }
    }
    private static void count(Map<String,Long> counts,String key,long n) {counts.merge(key,n,Math::addExact);}
}
