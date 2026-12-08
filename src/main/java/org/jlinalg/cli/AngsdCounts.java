/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReader;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.ValidationStringency;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;
import java.util.Set;

/** Single-sample ANGSD -doCounts 1 -iCounts 1. */
final class AngsdCounts {
    private AngsdCounts() {}
    static final String HELP="""
            angsd counts --bam FILE --region CHR[:FIRST-LAST] --out NEW
              Writes counts.icnts.gz with one 20-byte little-endian record per retained site:
              one-based position and A, C, G, T counts. One chromosome and one coordinate-sorted BAM per run.
              --revision 0.935|0.944 (default 0.935; --version is an alias), --min-mapq 0, --min-baseq 13, --trim 0,
              --trim5 0, --trim3 0, --remove-bads true, --proper-pairs true, --unique-only false,
              --min-depth 1, --max-depth 2147483647. The eager study used --min-mapq 30 --min-baseq 30.
              Both mates contribute at overlapping positions. Duplicate and unmapped reads are discarded.
              Set --proper-pairs false to include paired reads without the proper-pair flag. Singletons pass
              that filter. Supply the exact chromosome dictionary name and inspect metrics.tsv and WARNINGS.md.
            """;
    private static final Set<String> OPTIONS=Set.of("bam","region","out","version","revision","min-mapq","min-baseq",
            "trim","trim5","trim3","remove-bads","proper-pairs","unique-only","min-depth","max-depth");

    record Settings(String version,int mapq,int baseq,int trim,int trim5,int trim3,boolean removeBads,
                    boolean properPairs,boolean uniqueOnly,int minDepth,int maxDepth) {
        static Settings from(Map<String,String> o) {
            String v=o.getOrDefault("revision",o.getOrDefault("version","0.935"));
            if(o.containsKey("version") && !v.equals(o.get("version"))) throw new IllegalArgumentException("--revision and --version disagree");
            if (!Set.of("0.935","0.944").contains(v)) throw new IllegalArgumentException("--revision must be 0.935 or 0.944");
            int lo=integer(o,"min-depth",1),hi=integer(o,"max-depth",Integer.MAX_VALUE);
            if(lo>hi) throw new IllegalArgumentException("--min-depth exceeds --max-depth");
            return new Settings(v,FollowupSupport.integer(o,"min-mapq",0,0,255),FollowupSupport.integer(o,"min-baseq",13,0,255),
                    integer(o,"trim",0),integer(o,"trim5",0),integer(o,"trim3",0),FollowupSupport.bool(o,"remove-bads",true),
                    FollowupSupport.bool(o,"proper-pairs",true),FollowupSupport.bool(o,"unique-only",false),lo,hi);
        }
        private static int integer(Map<String,String> opts,String key,int fallback) {
            return FollowupSupport.integer(opts,key,fallback,0,Integer.MAX_VALUE);
        }
    }

    record Region(String chromosome,int first,int last) {
        static Region parse(String text,SAMFileHeader header) {
            int sep=text.lastIndexOf(':');
            String chrom=sep<0 ? text : text.substring(0,sep);
            var ref=header.getSequenceDictionary().getSequence(chrom);
            if(ref==null) throw new IllegalArgumentException("Unknown BAM sequence "+chrom);
            int first=1,last=ref.getSequenceLength();
            if(sep>=0 && sep+1<text.length()) {
                String interval=text.substring(sep+1);
                int dash=interval.indexOf('-');
                try {
                    if(dash<0) first=last=Integer.parseInt(interval);
                    else {
                        if(dash>0) first=Integer.parseInt(interval.substring(0,dash));
                        if(dash+1<interval.length()) last=Integer.parseInt(interval.substring(dash+1));
                    }
                } catch(NumberFormatException e) {throw new IllegalArgumentException("Invalid one-based region "+text,e);}
            }
            if(first<1 || last<first || last>ref.getSequenceLength()) throw new IllegalArgumentException("Region lies outside "+chrom+" (length "+ref.getSequenceLength()+")");
            return new Region(chrom,first,last);
        }
    }

    static int run(String[] args,PrintStream stdout,PrintStream stderr) {
        if(args.length==1 && Set.of("-h","--help","help").contains(args[0])) {stdout.print(HELP);return 0;}
        try {
            var options=FollowupSupport.options(args,OPTIONS);
            return VariantScoreAnalysis.execute("ANGSD","counts",options,stdout,stderr,(dir,manifest,warnings)->{
                Path bam=Path.of(FollowupSupport.required(options,"bam")).toAbsolutePath().normalize();
                if(!Files.isRegularFile(bam)) throw new VariantScoreAnalysis.Unavailable("Missing BAM: "+bam);
                var settings=Settings.from(options);
                String identity=FollowupSupport.hash(bam);
                var metrics=new Metrics();
                try(var reader=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(bam)) {
                    if(reader.type()!=SamReader.Type.BAM_TYPE) throw new IOException("--bam requires BAM input");
                    var region=Region.parse(FollowupSupport.required(options,"region"),reader.getFileHeader());
                    try(var output=new AngsdCountsWriter(dir.resolve("counts.icnts.gz"),settings.minDepth(),settings.maxDepth());
                        var iter=reader.hasIndex() ? reader.queryOverlapping(region.chromosome(),region.first(),region.last()) : reader.iterator()) {
                        int prior=0;
                        while(iter.hasNext()) {
                            var row=iter.next();
                            if(!region.chromosome().equals(row.getReferenceName()) || row.getAlignmentStart()>region.last()
                                    || row.getAlignmentEnd()<region.first()) continue;
                            if(row.getAlignmentStart()<prior) throw new IOException("BAM is out of coordinate order on "+region.chromosome());
                            prior=row.getAlignmentStart();
                            output.flushBefore(prior);
                            metrics.examined++;
                            if(admit(row,settings,metrics)) {
                                metrics.used++;
                                pileup(row,region,settings,output);
                            }
                        }
                        output.finish();
                        metrics.write(dir,output);
                        if(output.sites==0) warnings.add("No sites survived the selected region and read/base filters. Check the chromosome name, data coverage, quality thresholds and the proper-pair flag before using these counts.");
                        manifest.put("retained_sites",output.sites);
                        manifest.put("retained_bases",output.bases);
                    }
                    manifest.put("region",region.chromosome()+":"+region.first()+"-"+region.last());
                    manifest.put("index_used",reader.hasIndex());
                }
                if(!identity.equals(FollowupSupport.hash(bam))) throw new IOException("BAM changed during counting");
                if(metrics.noX0>0) warnings.add("The 0.944 uniqueness rule kept "+metrics.noX0+" alignments that lacked an X0 tag.");
                manifest.put("source_version",settings.version());
                manifest.put("bam_sha256",identity);
                manifest.put("mode","-doCounts 1 -iCounts 1");
            });
        } catch(IllegalArgumentException e) {
            stderr.println("FAIL2. "+e.getMessage()+". See angsd counts --help.");
            return 2;
        }
    }

    private static boolean admit(SAMRecord r,Settings s,Metrics m) {
        int f=r.getFlags();
        if((f&(4|1024))!=0 || r.getReadLength()==0 || r.getCigar().isEmpty()) {m.noData++;return false;}
        if(s.version().equals("0.944") && r.getAlignmentBlocks().isEmpty()) {m.noData++;return false;}
        if(s.removeBads() && (f&512)!=0) {m.bad++;return false;}
        if(s.properPairs() && (f&1)!=0 && (f&2)==0) {m.improper++;return false;}
        if(s.uniqueOnly() && !AngsdCountsTags.unique(r,s.version(),m)) {m.nonunique++;return false;}
        if(r.getMappingQuality()<s.mapq()) {m.mapq++;return false;}
        return true;
    }

    private static void pileup(SAMRecord r,Region range,Settings s,AngsdCountsWriter out) {
        byte[] seq=r.getReadBases(),qual=r.getBaseQualities();
        int n=seq.length,left=s.trim(),right=n-s.trim();
        if(r.getReadNegativeStrandFlag()) right=Math.min(right,n-s.trim3());
        else left=Math.max(left,s.trim5());
        for(var block:r.getAlignmentBlocks()) {
            int first=block.getReadStart()-1;
            int genomic=block.getReferenceStart();
            int from=Math.max(0,Math.max(left-first,range.first()-genomic));
            int to=Math.min(block.getLength(),Math.min(right-first,range.last()-genomic+1));
            for(int i=from;i<to;i++) {
                int j=first+i;
                if(qual.length!=0 && Byte.toUnsignedInt(qual[j])<s.baseq()) continue;
                int allele=switch(seq[j]) {case 'A','a'->0;case 'C','c'->1;case 'G','g'->2;case 'T','t'->3;default->-1;};
                if(allele>=0) out.add(genomic+i,allele);
            }
        }
    }

    static final class Metrics {
        long examined,used,noData,bad,improper,nonunique,mapq,noX0;
        void write(Path dir,AngsdCountsWriter out) throws IOException {
            try(var t=VariantScoreAnalysis.output(dir,"metrics.tsv","metric","value")) {
                t.printRecord("overlapping_alignments",examined);t.printRecord("accepted_alignments",used);
                t.printRecord("unmapped_duplicate_or_no_data",noData);t.printRecord("failed_qc",bad);
                t.printRecord("improper_pair",improper);t.printRecord("nonunique",nonunique);t.printRecord("low_mapping_quality",mapq);
                t.printRecord("0.944_missing_X0_kept",noX0);t.printRecord("sites_filtered_by_depth",out.depthFiltered);
                t.printRecord("retained_sites",out.sites);t.printRecord("retained_bases",out.bases);
            }
        }
    }
}
