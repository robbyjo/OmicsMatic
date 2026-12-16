/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import htsjdk.variant.variantcontext.*;
import htsjdk.variant.vcf.VCFFileReader;
import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Forced-input full allele observations in the FreeBayes 1.3.4/1.3.2 known-variant workflow. */
final class FreeBayesObservations {
    private FreeBayesObservations() {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.println("freebayes observations --reference REF.fa --bam ALN.bam --variants KNOWN.vcf --out NEW");
            out.println("Supply a FASTA with .fai, coordinate-sorted alignments, and matching sorted VCF targets.");
            out.println("Count full reference/alternate read observations per sample and ALT, including strand.");
            out.println("--edition 1.3.4|1.3.2 --min-mapq 1 --use-duplicates false");
            out.println("Inspect observations.tsv and WARNINGS.md for uncovered sites and haplotypes requiring an original known-allele run.");
            return 0;
        }
        try {
            var o=FollowupSupport.options(args,Set.of("reference","bam","variants","out","edition","min-mapq","use-duplicates"));
            return VariantScoreAnalysis.execute("FreeBayes","observations",o,out,err,(products,m,warnings)-> {
                String edition=o.getOrDefault("edition","1.3.4");
                if (!Set.of("1.3.2","1.3.4").contains(edition)) throw new IOException("Choose --edition 1.3.4 or 1.3.2");
                int mapq=FollowupSupport.integer(o,"min-mapq",1,0,255);
                boolean dup=FollowupSupport.bool(o,"use-duplicates",false);
                Path ref=file(o,"reference"), bam=file(o,"bam"), known=file(o,"variants");
                Path fai=Path.of(ref+".fai");
                if (!Files.isRegularFile(fai)) throw new VariantScoreAnalysis.Unavailable("Missing FASTA index "+fai+"; use samtools faidx on the selected FASTA");
                try(var fasta=new IndexedFastaSequenceFile(ref);
                    var align=SamReaderFactory.makeDefault().referenceSequence(ref.toFile()).validationStringency(ValidationStringency.SILENT).open(bam);
                    var vcf=new VCFFileReader(known,false);
                    var variants=vcf.iterator();
                    var reads=align.iterator();
                    var table=VariantScoreAnalysis.output(products,"observations.tsv","chrom","pos","id","ref","alt_index","alt",
                        "sample","status","RO","AO","SRF","SRR","SAF","SAR","other_full","partial","detail")) {
                    if(align.getFileHeader().getSortOrder()!=SAMFileHeader.SortOrder.coordinate)
                        throw new IOException("Coordinate-sort the alignment and set SO:coordinate in its header");
                    var groups=new FreeBayesReadWindow(align.getFileHeader(),reads,mapq,dup);
                    var genome=new FreeBayesAlleleProjection.Reference(fasta);
                    long inputs=0, unsupported=0, zero=0, observed=0;
                    var dict=align.getFileHeader().getSequenceDictionary();
                    VariantContext next=variants.hasNext()?variants.next():null;
                    int prevChr=-1,prevPos=0;
                    while(next!=null) {
                        var v=next;
                        var seq=dict.getSequence(v.getContig());
                        if(seq==null) throw new IOException("VCF contig absent from alignment dictionary: "+v.getContig());
                        int chrom=seq.getSequenceIndex();
                        if (!genome.matches(seq)) throw new IOException("FASTA and alignment contig lengths disagree for "+seq.getSequenceName());
                        var block=new ArrayList<FreeBayesAlleleProjection.Target>();
                        int end=v.getStart();
                        do {
                            if(chrom<prevChr || chrom==prevChr && next.getStart()<prevPos)
                                throw new IOException("Sort VCF by alignment dictionary and coordinate at "+next.getContig()+":"+next.getStart());
                            prevChr=chrom;prevPos=next.getStart();
                            var target=new FreeBayesAlleleProjection.Target(next,seq,genome);
                            block.add(target); end=Math.max(end,target.end);
                            next=variants.hasNext()?variants.next():null;
                        } while(next!=null && next.getContig().equals(v.getContig()) && next.getStart()<=end);
                        for (var site:block) {
                            inputs++;
                            if(block.size()>1) site.reason="overlapping input-allele spans";
                            var counts=new LinkedHashMap<String,FreeBayesAlleleProjection.Counts>();
                            for (String sample:groups.samples) counts.put(sample,new FreeBayesAlleleProjection.Counts(site.alleles.size()));
                            if(site.reason==null) {
                                for(var read:groups.at(chrom,site.start,site.end)) {
                                    var count=counts.get(read.sample());
                                    site.observe(read.alignment(),genome,count);
                                    if(site.reason!=null) break;
                                }
                            }
                            if(site.reason!=null) unsupported++;
                            for (var entry:counts.entrySet()) {
                                var count=entry.getValue();
                                boolean hasFull=count.full()>0;
                                if(site.reason==null) { if(hasFull) observed++; else zero++; }
                                String status=site.reason!=null ? "requires_original" : hasFull ? "observed" : "no_full_observation";
                                String detail=site.reason!=null?site.reason:hasFull?"":"no complete non-N observation";
                                for (int i=0;i<site.alleles.size();i++) {
                                    boolean numeric=hasFull && site.reason==null;
                                    table.printRecord(site.contig,site.start,site.id,site.ref,i+1,site.alleles.get(i),entry.getKey(),status,
                                        numeric?count.fwd[0]+count.rev[0]:"",numeric?count.fwd[i+1]+count.rev[i+1]:"",
                                        numeric?count.fwd[0]:"",numeric?count.rev[0]:"",numeric?count.fwd[i+1]:"",numeric?count.rev[i+1]:"",
                                        site.reason==null?count.other:"",site.reason==null?count.partial:"",detail);
                                }
                            }
                        }
                    }
                    if(inputs==0) throw new IOException("The known-variant VCF has no target records");
                    if(unsupported>0) warnings.add(unsupported+" target records require the original FreeBayes caller for decomposition, indel realignment or overlapping haplotypes. See the per-row detail; use the known-allele original mode for these targets.");
                    if(zero>0) warnings.add(zero+" sample-target combinations had no full allele observation. Their RO/AO fields are blank. Check read coverage, alignment filters and sample IDs.");
                    m.put("edition",edition);m.put("known_target_records",inputs);m.put("sample_names",groups.samples);
                    m.put("sample_targets_with_full_observations",observed);m.put("sample_targets_without_full_observations",zero);
                    m.put("target_records_requiring_original",unsupported);m.put("forced_allele_mode","report-monomorphic, only-use-input-alleles, min-alternate-fraction=0");
                    var hashes=new LinkedHashMap<String,String>();
                    if (m.get("input_sha256") instanceof Map<?,?> recorded)
                        recorded.forEach((key,value)->hashes.put(key.toString(),value.toString()));
                    hashes.put("bam",FollowupSupport.hash(bam));hashes.put("variants",FollowupSupport.hash(known));
                    if(!hashes.containsKey("reference")) hashes.put("reference",FollowupSupport.hash(ref));
                    hashes.put("reference_index",FollowupSupport.hash(fai));
                    m.put("input_sha256",hashes);
                }
            });
        } catch(Exception e) { err.println("FAIL2. "+e.getMessage()+". See freebayes observations --help.");return 2; }
    }

    private static Path file(Map<String,String> o,String key) throws IOException {
        Path p=Path.of(FollowupSupport.required(o,key));
        if(!Files.isRegularFile(p)) throw new NoSuchFileException(p.toString());
        return p;
    }
}
