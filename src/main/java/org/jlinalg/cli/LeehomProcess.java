/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

final class LeehomProcess {
    private LeehomProcess() {}
    static final String HELP = """
            leehom process (--r1 R1.fq[.gz] [--r2 R2.fq[.gz]] | --bam unmapped.bam) --out NEW
              Use --revision 1.1.5 (Ranis, default) or --revision fa36f20 (Shimao) on single reads or pairs.
              --ancient-dna true accepts sufficiently supported partial overlaps. Set --adapter-forward and
              --adapter-reverse for the library. Use --key1, --key2 and --allow-missing for library keys.
              --quality-offset 33 or 64 selects FASTQ encoding. BAM uses Phred+33 characters internally.
              --allow-aligned true permits prealigned BAM; realign changed reads before coordinate-based use.
              --keep-original true writes duplicate-marked BAM records. The multi driver duplicates the first
              encountered mate and the merged record for a successful pair. The single driver duplicates both mates.
              --min-overlap N and --min-length N additionally write eligible-merged.fq.gz or eligible-merged.bam
              from successful pair merges. For the Shimao study, use 11 and 30 respectively. Read report.tsv
              for original driver tallies and study-filter.tsv for post-merge selection. --driver single|multi
              defaults to single for 1.1.5 and multi for fa36f20. The multi driver counts each paired FASTQ
              cluster twice in nominal Total. The original C++ counter can lose increments across threads.
              manifest.json reports the number of input clusters.
            """;

    record Selection(boolean enabled, int overlap, int length) {
        static Selection from(Map<String,String> options) {
            return new Selection(options.containsKey("min-overlap") || options.containsKey("min-length"),
                    FollowupSupport.integer(options,"min-overlap",0,0,Integer.MAX_VALUE),
                    FollowupSupport.integer(options,"min-length",0,0,Integer.MAX_VALUE));
        }
    }
    static final class Tally {
        long total, trimmedMerged, overlapMerged, retained, trimmedSingle, chimeras, failedKeys;
        long eligible, belowOverlap, belowLength, belowBoth;

        void count(LeehomKernel.Result result, boolean paired, int longerMate) {
            total++;
            switch (result.code()) {
                case 'K' -> failedKeys++;
                case 'D' -> chimeras++;
                case ' ' -> {
                    if (result.sequence().isEmpty()) retained++;
                    else if (!paired) trimmedSingle++;
                    else if (result.sequence().length() > longerMate) overlapMerged++;
                    else trimmedMerged++;
                }
                default -> throw new IllegalArgumentException("Unrecognized leeHom return code " + result.code());
            }
        }

        boolean admit(LeehomKernel.Result result, Selection cut) {
            boolean overlapOK = result.overlap() >= cut.overlap(), lengthOK = result.sequence().length() >= cut.length();
            if (!overlapOK) belowOverlap++;
            if (!lengthOK) belowLength++;
            if (!overlapOK && !lengthOK) belowBoth++;
            if (overlapOK && lengthOK) eligible++;
            return overlapOK && lengthOK;
        }

        void write(Path dir, Selection cut, boolean doubleFastqTotal) throws IOException {
            var counts = new LinkedHashMap<String,Long>();
            counts.put("Total",doubleFastqTotal ? Math.multiplyExact(total,2L) : total);
            counts.put("Merged (trimming)",trimmedMerged);
            counts.put("Merged (overlap)",overlapMerged);
            counts.put("Kept PE/SR",retained);
            counts.put("Trimmed SR",trimmedSingle);
            counts.put("Adapter dimers/chimeras",chimeras);
            counts.put("Failed Key",failedKeys);
            try (var t=VariantScoreAnalysis.output(dir,"report.tsv","metric","clusters")) {
                for (var e : counts.entrySet()) t.printRecord(e.getKey(),e.getValue());
            }
            if (cut.enabled()) writeSelection(dir,cut,trimmedMerged+overlapMerged);
        }

        void writeSelection(Path dir, Selection cut, long merged) throws IOException {
            try (var t=VariantScoreAnalysis.output(dir,"study-filter.tsv","minimum_overlap","minimum_length",
                        "merged_clusters","eligible_merged","below_overlap","below_length","below_both")) {
                t.printRecord(cut.overlap(),cut.length(),merged,eligible,belowOverlap,belowLength,belowBoth);
            }
        }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            var keys = new HashSet<>(LeehomKernel.OPTIONS);
            keys.addAll(List.of("r1","r2","bam","out","keep-original","allow-aligned","min-overlap","min-length","driver"));
            Map<String,String> opts = FollowupSupport.options(args,keys);
            return VariantScoreAnalysis.execute("leeHom","process",opts,out,err,(dir, manifest, warnings) -> {
                boolean bam = opts.containsKey("bam");
                if (bam == opts.containsKey("r1") || bam && opts.containsKey("r2"))
                    throw new IOException("Supply --bam alone or --r1 with optional --r2");
                var paths = new LinkedHashMap<String,Path>();
                for (String key : List.of("bam","r1","r2")) if (opts.containsKey(key)) {
                    Path file = Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
                    if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Missing --"+key+" file "+file);
                    paths.put(key,file);
                }
                if (paths.containsKey("r2") && Files.isSameFile(paths.get("r1"),paths.get("r2")))
                    throw new IOException("Supply distinct first and second read files");
                Selection cut=Selection.from(opts);
                if (!bam && !paths.containsKey("r2") && cut.enabled())
                    throw new IOException("Study selection requires paired input");
                if (!bam && (opts.containsKey("keep-original") || opts.containsKey("allow-aligned")))
                    throw new IOException("--allow-aligned and --keep-original apply to BAM input");
                if (bam && FollowupSupport.integer(opts,"quality-offset",33,33,64)!=33)
                    throw new IOException("BAM stores numeric Phred qualities; use --quality-offset 33 for this workflow");
                boolean keep=FollowupSupport.bool(opts,"keep-original",false);
                boolean aligned=FollowupSupport.bool(opts,"allow-aligned",false);
                var kernel=LeehomKernel.fromOptions(opts);
                String driver=opts.getOrDefault("driver",kernel.revision().equals("fa36f20") ? "multi" : "single");
                if (!driver.equals("single") && !driver.equals("multi")) throw new IOException("--driver must be single or multi");
                var tally=new Tally();
                var hashes=new LinkedHashMap<String,String>();
                for (var path : paths.entrySet()) hashes.put(path.getKey(),FollowupSupport.hash(path.getValue()));
                manifest.put("input_sha256",hashes);
                if (bam) LeehomBam.process(paths.get("bam"),dir,kernel,tally,cut,keep,aligned,driver.equals("multi"));
                else LeehomFastq.process(paths.get("r1"),paths.get("r2"),dir,kernel,tally,cut,driver.equals("multi"));
                for (var path : paths.entrySet())
                    if (!FollowupSupport.hash(path.getValue()).equals(hashes.get(path.getKey())))
                        throw new IOException("Input changed during processing: "+path.getValue());
                if (aligned) warnings.add("Aligned BAM input was enabled. Historical leeHom retains source alignment fields on changed reads. Realign the sequences before coordinate-based analysis.");
                boolean doubleFastqTotal=driver.equals("multi") && paths.containsKey("r2");
                if (doubleFastqTotal) warnings.add("The multi FASTQ driver nominally counts every pair twice in Total. The original C++ counter can lose concurrent increments. Use manifest.json clusters for the observed number of pairs.");
                tally.write(dir,cut,doubleFastqTotal);
                manifest.put("total_tally",doubleFastqTotal ? "deterministic nominal multi FASTQ count (2 x clusters)" : "input clusters");
                manifest.put("driver",driver);
                manifest.put("source_revision",kernel.revision());
                manifest.put("tie_break_seed",kernel.seed());
                manifest.put("clusters",tally.total);
                manifest.put("study_selection",cut.enabled());
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. "+ex.getMessage()+". See leehom --help.");
            return 2;
        }
    }
}
