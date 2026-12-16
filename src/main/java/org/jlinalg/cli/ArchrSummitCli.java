/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.reference.FastaSequenceIndex;
import htsjdk.samtools.reference.IndexedFastaSequenceFile;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.ArchrSummitConsensus.Peak;
import org.jlinalg.sequence.FastaIndexes;

final class ArchrSummitCli {
    private ArchrSummitCli() {}
    static final String HELP = """
            archr reproducible-peaks --roster GROUPS.tsv --fasta GENOME.fa --fai GENOME.fa.fai
                  --blacklist MASK.bed|none --build ASSEMBLY --out NEW
                  [--extend-summits 250] [--min-reps 2|majority] [--max-peaks 150000]
                  [--peaks-per-cell 500] [--exclude-chr chrM,chrY|none] [--seqlevels ORDER.txt]
              Roster columns: group, replicate, cells, summits. Repeat the distinct group cell count
              for each replicate and provide the original one-base MACS2 summit BED5. Relative paths
              resolve from the roster. Include empty replicate files when they were part of the study.
              Outputs groups.tsv, union.tsv and union.bed use zero-based, half-open coordinates.
              Human primary chromosomes sort numerically, then X, Y and mitochondrial chromosomes.
              With other contigs the FAI supplies the default order. For exact cap tie ordering supply
              ArchR sortSeqlevels in ORDER.txt, one sequence per line. Group/replicate IDs sort in C order.
            """;
    private static final Set<String> OPTIONS = Set.of("roster","fasta","fai","blacklist","build","out",
            "extend-summits","min-reps","max-peaks","peaks-per-cell","exclude-chr","seqlevels");
    private static final String[] COLUMNS = {"chrom","start","end","summit","group","replicate","name",
            "score","replicate_quantile","group_quantile","support","gc"};

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("ArchR","reproducible-peaks",options,out,err,
                    (dir,manifest,warnings) -> evaluate(options,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See archr reproducible-peaks --help.");
            return 2;
        }
    }

    private static int humanChromosome(String value) {
        String name = value.startsWith("chr") ? value.substring(3) : value;
        return switch (name) {
            case "X" -> 23;
            case "Y" -> 24;
            case "M" -> 25;
            case "MT" -> 26;
            default -> name.matches("[1-9]|1[0-9]|2[0-2]") ? Integer.parseInt(name) : -1;
        };
    }

    private static Comparator<Peak> order(FastaSequenceIndex index, Path seqlevels) throws IOException {
        var ranks = new HashMap<String,Integer>();
        if (seqlevels == null) {
            var names = new ArrayList<String>();
            for (var r : index) names.add(r.getContig());
            if (names.stream().allMatch(n -> humanChromosome(n) > 0))
                names.sort(Comparator.comparingInt(ArchrSummitCli::humanChromosome).thenComparing(n -> n));
            for (String name : names) ranks.put(name,ranks.size());
        } else {
            for (String row : Files.readAllLines(seqlevels)) {
                if (!index.hasIndexEntry(row) || ranks.putIfAbsent(row,ranks.size()) != null)
                    throw new IOException("Unknown or repeated sequence in the supplied order: " + row);
            }
            if (ranks.size() != index.size()) throw new IOException("Explicit order must list every indexed sequence");
        }
        return Comparator.comparingInt((Peak p) -> ranks.getOrDefault(p.chrom,Integer.MAX_VALUE))
                .thenComparing(p -> p.chrom).thenComparingLong(p -> p.summit);
    }

    private static boolean passesSequence(Peak p, long start, long end, IndexedFastaSequenceFile reference) {
        long gc = 0, ns = 0;
        for (long at = start; at < end; at += 65536) {
            var bases = reference.getSubsequenceAt(p.chrom,at + 1,Math.min(end,at + 65536)).getBases();
            for (byte base : bases) {
                switch (Character.toUpperCase((char)base)) {
                    case 'C','G' -> gc++;
                    case 'N' -> ns++;
                }
            }
        }
        p.gc = ArchrSummitConsensus.roundFraction((double)gc / (end-start),10000);
        return ArchrSummitConsensus.roundFraction((double)ns / (end-start),10000) < 0.001;
    }

    private static void write(VariantScoreAnalysis.TableWriter writer, Peak p, int flank, boolean single)
            throws IOException {
        writer.printRecord(p.chrom,p.summit-flank,p.summit+flank+1,p.summit,p.group,p.replicate,p.name,
                p.score,p.replicateQuantile,p.groupQuantile,single ? "NA" : p.support,p.gc);
    }

    private static void evaluate(Map<String,String> options, Path dir, Map<String,Object> manifest,
                                 List<String> warnings) throws Exception {
        var used = new ArchrSummitInputs.FilesUsed();
        Path roster = used.add(Path.of(FollowupSupport.required(options,"roster")));
        Path fasta = used.add(Path.of(FollowupSupport.required(options,"fasta")));
        Path fai = used.add(Path.of(FollowupSupport.required(options,"fai")));
        String build = FollowupSupport.required(options,"build");
        String mask = FollowupSupport.required(options,"blacklist");
        Path blacklist = mask.equals("none") ? null : used.add(Path.of(mask));
        Path levels = options.containsKey("seqlevels") ? used.add(Path.of(options.get("seqlevels"))) : null;
        int flank = ArchrSummitInputs.integer(options.getOrDefault("extend-summits","250"),"extend-summits",0);
        int limit = ArchrSummitInputs.integer(options.getOrDefault("max-peaks","150000"),"max-peaks",1);
        int perCell = ArchrSummitInputs.integer(options.getOrDefault("peaks-per-cell","500"),"peaks-per-cell",1);
        String minRep = options.getOrDefault("min-reps","2");
        int minimum = minRep.equals("majority") ? 0 : ArchrSummitInputs.integer(minRep,"min-reps",1);
        String omit = options.getOrDefault("exclude-chr","chrM,chrY");
        Set<String> excluded = omit.equals("none") ? Set.of() : Set.of(omit.split(",",-1));
        if (excluded.contains("")) throw new IOException("Empty chromosome in --exclude-chr");

        var groups = ArchrSummitInputs.readRoster(roster,ArchrSummitInputs.Blacklist.read(blacklist),excluded,used);
        var index = FastaIndexes.verified(fasta,fai);
        Comparator<Peak> genomicOrder = order(index,levels);
        var groupPeaks = new ArrayList<Peak>();
        try (var reference = new IndexedFastaSequenceFile(fasta,index);
             var table = VariantScoreAnalysis.output(dir,"groups.tsv",COLUMNS);
             var counts = VariantScoreAnalysis.output(dir,"group-summary.tsv","group","replicates","cells",
                     "summits","excluded_chr","blacklisted_summits","reproducible","outside_reference",
                     "n_filter","capped","retained")) {
            for (var entry : groups.entrySet()) {
                var group = entry.getValue();
                int replicates = group.replicates.size();
                int required = minimum == 0 ? replicates / 2 + 1 : minimum;
                var peaks = ArchrSummitConsensus.reproducible(group.replicates,genomicOrder,flank,required);
                int outside = 0, nFailed = 0;
                var eligible = new ArrayList<Peak>();
                for (Peak p : peaks) {
                    long start = p.summit - flank, end = p.summit + flank + 1;
                    if (!index.hasIndexEntry(p.chrom) || start < 0 || end > index.getIndexEntry(p.chrom).getSize())
                        outside++;
                    else if (!passesSequence(p,start,end,reference)) nFailed++;
                    else eligible.add(p);
                }
                eligible.sort(Comparator.comparingDouble((Peak p) -> p.groupQuantile).reversed().thenComparing(genomicOrder));
                int cap = (int)Math.min(limit, (long)group.cells * perCell);
                if (levels == null && eligible.size() > cap) {
                    double boundary = eligible.get(cap-1).groupQuantile;
                    if (boundary == eligible.get(cap).groupQuantile && eligible.stream()
                            .filter(p -> p.groupQuantile == boundary).map(p -> p.chrom).distinct().limit(2).count() > 1)
                        warnings.add("Group " + entry.getKey() + " has a retention-cap tie across chromosomes. Verify the output sequence order against the study or supply --seqlevels.");
                }
                List<Peak> kept = eligible.subList(0,Math.min(eligible.size(),cap));
                for (Peak p : kept) write(table,p,flank,replicates == 1);
                groupPeaks.addAll(kept);
                counts.printRecord(entry.getKey(),replicates,group.cells,group.input,group.excluded,
                        group.blacklisted,peaks.size(),outside,nFailed,eligible.size()-kept.size(),kept.size());
                if (kept.isEmpty()) warnings.add("Group " + entry.getKey() + " retained zero peaks. Inspect group-summary.tsv and its input summit files.");
                if (outside > 0) warnings.add("Group " + entry.getKey() + " contains windows outside the reference. Check its assembly, contig names and window boundaries.");
            }
        }
        List<Peak> union = ArchrSummitConsensus.nonOverlapping(groupPeaks,p -> p.groupQuantile,genomicOrder,flank);
        try (var tsv = VariantScoreAnalysis.output(dir,"union.tsv",COLUMNS);
             var bed = Files.newBufferedWriter(dir.resolve("union.bed"))) {
            for (Peak p : union) {
                write(tsv,p,flank,groups.get(p.group).replicates.size() == 1);
                bed.write(p.chrom + "\t" + (p.summit-flank) + "\t" + (p.summit+flank+1));
                bed.newLine();
            }
        }
        used.check();
        var hashes = new LinkedHashMap<String,String>();
        used.hashes.forEach((p,h) -> hashes.put(p.toString(),h));
        manifest.put("input_sha256",hashes);
        manifest.put("genome_build",build);
        manifest.put("group_peaks",groupPeaks.size());
        manifest.put("union_peaks",union.size());
        manifest.put("minimum_replicates",minRep);
        manifest.put("single_replicate_rule","ArchR retains single-replicate candidates with NA reproducibility");
    }
}
