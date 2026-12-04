/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import org.jlinalg.sequence.RseqcGeneModel;
import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;

/** Native RNA alignment, strandness and annotation-distribution QC for the 3.0.1 and 4.0.0 profiles. */
public final class RseqcCli {
    private RseqcCli() {}
    private static final String HELP = """
        rseqc bam-stat --input ALIGNMENTS [--mapq 30]
        rseqc infer-experiment --input ALIGNMENTS --bed GENES.bed [--mapq 30] [--sample-size 200000] [--fail-above 0.30]
        rseqc read-distribution --input ALIGNMENTS --bed GENES.bed
        Uses native Java with the shared behavior of RSeQC 3.0.1 and 4.0.0. Results are TSV on stdout.
        Input is a local SAM or BAM. Sampling follows file order. Strandness accepts BED6 or BED12.
        Read distribution requires BED12 including coding and exon boundaries. Use a matching assembly.
        --fail-above compares the unrounded failed-to-determine fraction with a strict upper threshold.
        Mixed layouts or no usable reads have no strandness fractions or threshold decision.
        """;
    private static final List<String> STATS = List.of("total_records","qc_failed","duplicate","secondary","unmapped",
            "below_mapq","unique","read1","read2","forward","reverse","non_splice","splice","proper_pair","proper_pair_diff_chrom");
    private record Options(String method,Path input,Path bed,int mapq,int sampleSize,BigDecimal threshold) {}

    private static Options parse(String[] args) {
        if (args.length<3 || args.length%2!=1) throw new IllegalArgumentException("Expected a method and named options");
        Set<String> allowed=switch(args[0]) {
            case "bam-stat" -> Set.of("--input","--mapq");
            case "infer-experiment" -> Set.of("--input","--bed","--mapq","--sample-size","--fail-above");
            case "read-distribution" -> Set.of("--input","--bed");
            default -> throw new IllegalArgumentException("Unknown RSeQC method " + args[0]);
        };
        Map<String,String> o=new HashMap<>();
        for (int i=1;i<args.length;i+=2) if (!allowed.contains(args[i]) || args[i+1].isBlank() || o.putIfAbsent(args[i],args[i+1])!=null)
            throw new IllegalArgumentException("Invalid or repeated option "+args[i]);
        if (!o.containsKey("--input") || (allowed.contains("--bed") && !o.containsKey("--bed"))) throw new IllegalArgumentException("Missing input or gene model");
        int mapq=Integer.parseInt(o.getOrDefault("--mapq","30")), sample=Integer.parseInt(o.getOrDefault("--sample-size","200000"));
        BigDecimal threshold=o.containsKey("--fail-above") ? new BigDecimal(o.get("--fail-above")) : null;
        if(mapq<0 || mapq>255 || sample<1 || (threshold!=null && (threshold.signum()<0 || threshold.compareTo(BigDecimal.ONE)>0)))
            throw new IllegalArgumentException("Check MAPQ (0–255), positive sample size and fraction (0–1)");
        return new Options(args[0],Path.of(o.get("--input")),o.containsKey("--bed")?Path.of(o.get("--bed")):null,mapq,sample,threshold);
    }

    static int run(String[] args,PrintStream out,PrintStream err) {
        if (Arrays.equals(args,new String[]{"--help"})) {out.print(HELP); return 0;}
        try {
            Options o=parse(args);
            RseqcGeneModel model=o.bed==null?null:new RseqcGeneModel(o.bed,o.method.equals("read-distribution"));
            try (SamReader reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(o.input)) {
                if (reader.type()!=SamReader.Type.SAM_TYPE && reader.type()!=SamReader.Type.BAM_TYPE)
                    throw new IOException("Supply a SAM or BAM file");
                String report=switch(o.method) {
                    case "bam-stat" -> stats(reader,o.mapq);
                    case "infer-experiment" -> strandness(reader,model,o,err);
                    default -> distribution(reader,model,err);
                };
                out.print(report);
                return 0;
            }
        } catch (Exception failure) {
            err.println("ERROR: "+failure.getMessage()+"\nCheck the SAM/BAM, BED annotation and options. See rseqc --help.");
            return 2;
        }
    }

    private static int excluded(int flags) {
        if ((flags&0x200)!=0) return 1;
        if ((flags&0x400)!=0) return 2;
        if ((flags&0x100)!=0) return 3;
        if ((flags&0x4)!=0) return 4;
        return 0;
    }

    private static String stats(SamReader reader,int mapq) {
        long[] n=new long[STATS.size()];
        for (SAMRecord read : reader) {
            n[0]++;
            int reason=excluded(read.getFlags());
            if (reason!=0) { n[reason]++; continue; }
            if (read.getMappingQuality()<mapq) { n[5]++; continue; }
            n[6]++;
            if ((read.getFlags()&0x40)!=0) n[7]++;
            if ((read.getFlags()&0x80)!=0) n[8]++;
            n[read.getReadNegativeStrandFlag()?10:9]++;
            n[read.getCigar().containsOperator(CigarOperator.N)?12:11]++;
            if ((read.getFlags()&2)!=0) {
                n[13]++;
                if (!Objects.equals(read.getReferenceIndex(),read.getMateReferenceIndex())) n[14]++;
            }
        }
        StringBuilder report=new StringBuilder("metric\tvalue\n");
        for (int i=0;i<n.length;i++) metric(report,STATS.get(i),n[i]);
        return report.toString();
    }

    private static String strandness(SamReader reader,RseqcGeneModel model,Options o,PrintStream err) {
        long paired=0,single=0,first=0,second=0,ambiguous=0;
        for (SAMRecord read:reader) {
            if (excluded(read.getFlags())!=0 || read.getMappingQuality()<o.mapq) continue;
            int length=0;
            for (CigarElement el:read.getCigar()) {
                var op=el.getOperator();
                if (op.consumesReadBases() && op!=CigarOperator.S) length+=el.getLength();
            }
            long start=read.getAlignmentStart()-1L;
            int strands=model.strands(read.getReferenceName(),start,start+length);
            if (strands==0) continue;
            boolean mate2=false;
            if (read.getReadPairedFlag()) {
                if ((read.getFlags()&0xc0)==0) throw new IllegalArgumentException("Paired alignment lacks a mate number");
                mate2=(read.getFlags()&0x80)!=0;
                paired++;
            } else single++;
            if (strands==3) ambiguous++;
            else {
                boolean same=(strands==2)==read.getReadNegativeStrandFlag();
                if (same!=mate2) first++; else second++;
            }
            if (paired+single==o.sampleSize) break;
        }
        long usable=paired+single;
        boolean known=usable>0 && (paired==0 || single==0);
        StringBuilder report=new StringBuilder("metric\tvalue\n");
        metric(report,"layout",known ? (paired>0 ? "paired" : "single") : "unknown");
        metric(report,"usable",usable);
        if(o.sampleSize<1000) err.println("WARNING: Requested fewer than 1,000 usable alignments. Interpret fractions with the sample size.");
        if (!known) err.println("WARNING: "+(usable==0?"No usable overlaps. Check reference names, assembly and mapping quality.":"Mixed paired and single alignments. Separate the libraries to infer strandness."));
        metric(report,"first_fraction",known ? Double.toString(first/(double)usable) : "NA");
        metric(report,"second_fraction",known ? Double.toString(second/(double)usable) : "NA");
        metric(report,"failed_fraction",known ? Double.toString(ambiguous/(double)usable) : "NA");
        metric(report,"ambiguous_overlaps",ambiguous);
        if (o.threshold!=null) {
            boolean exceeds=known && BigDecimal.valueOf(ambiguous).compareTo(o.threshold.multiply(BigDecimal.valueOf(usable)))>0;
            metric(report,"exceeds_threshold",known ? Boolean.toString(exceeds) : "NA");
            if (exceeds) err.println("WARNING: Failed strandness fraction exceeds " + o.threshold + ". Review the sample with the other study QC metrics.");
        }
        return report.toString();
    }

    private static String distribution(SamReader reader,RseqcGeneModel model,PrintStream err) {
        long reads=0,tags=0,assigned=0;
        long[] counts=new long[RseqcGeneModel.FEATURES.size()];
        for (SAMRecord read:reader) {
            if (excluded(read.getFlags())!=0) continue;
            reads++;
            long pos=read.getAlignmentStart()-1L;
            for (CigarElement el:read.getCigar()) {
                int n=el.getLength();
                // Historical fetch_exon emits an M block, advances S/D/N, and ignores I, = and X.
                switch(el.getOperator()) {
                    case M -> {
                        tags++;
                        if (model.assign(read.getReferenceName(),pos+n/2,counts)) assigned++;
                        pos+=n;
                    }
                    case S,D,N -> pos+=n;
                    default -> { }
                }
            }
        }
        StringBuilder report=new StringBuilder("metric\tvalue\n");
        metric(report,"total_reads",reads);
        metric(report,"total_tags",tags);
        metric(report,"assigned_tags",assigned);
        report.append("group\ttotal_bases\ttag_count\ttags_per_kb\n");
        for (int i=0;i<counts.length;i++) report.append(RseqcGeneModel.FEATURES.get(i)).append('\t')
                .append(model.bases(i)).append('\t').append(counts[i]).append('\t')
                .append(counts[i]*1000.0/(model.bases(i)+1)).append('\n');
        if (tags>0 && assigned==0) err.println("WARNING: No tags fell inside eligible annotations. Check assembly and gene model.");
        return report.toString();
    }

    private static void metric(StringBuilder report,String name,Object value) { report.append(name).append('\t').append(value).append('\n'); }
}
