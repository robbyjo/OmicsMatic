/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Read-pair contamination QC for a single human diploid sample (R047). */
public final class ReadHapsCli {
    private ReadHapsCli() {}

    private static final String HELP = """
            read-haps --input sample.bam --markers sites.txt --vcf sample.vcf.gz --out NEW
            Native Java, deCODE revision 763b74e, default single-operation CIGAR mode.
            Supply one coordinate-sorted paired-end BAM and its BAI, reliable chromosome
            and 1-based position pairs (no header), and one matching sample with GT and PL.
            --index PATH           defaults to sample.bam.bai or sample.bai
            --qual 30              minimum base quality
            --mapq 30              minimum alignment quality
            --phred 40             minimum PL for both homozygotes
            --window 1000          read-pair window in bases
            --npairs 10000         require strictly more included pairs for upstream PASS
            --error 0.002          require a double-error fraction strictly below this value
            --freemix-percent N    optional separate R047 contamination check, in percent
            Review WARNINGS.md, analysis-status.json, pairs.tsv and summary.tsv.
            NO_RESULT means the summary is undefined. A QC FAIL is a completed measurement.
            SKIP3. Supply missing files. FAIL2. Correct input or options. Retry in a new directory.
            See docs/literature/catalog-20261220/README.md for source-specific limitations.
            """;

    public static int run(String[] args, PrintStream output, PrintStream error) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) {
            output.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, Set.of("out","input","index","markers","vcf","qual","mapq","phred",
                    "window","npairs","error","freemix-percent"));
            var warnings = new ArrayList<String>();
            int[] code = {0};
            externalTransaction(opts,"read-haps",(folder,manifest)-> {
                String status;
                try {
                    status = analyze(opts,folder,manifest,warnings);
                } catch (Exception e) {
                    for (String n : List.of("summary.tsv","pairs.tsv","study.tsv"))
                        Files.deleteIfExists(folder.resolve(n));
                    warnings.clear();
                    boolean skip = e instanceof NoSuchFileException || e instanceof AccessDeniedException;
                    status = skip ? "skipped" : "failed";
                    code[0] = skip ? 3 : 2;
                    warnings.add((skip ? "SKIP3. ANALYSIS SKIPPED. " : "FAIL2. ANALYSIS FAILED. ")
                            + Objects.toString(e.getMessage(),e.getClass().getSimpleName()) + ". "
                            + (skip ? "Restore readable BAM, BAI, marker list and VCF."
                                    : "Check BAM indexing, marker coordinates, GT, PL and options.")
                            + " See read-haps --help and retry in a new directory.");
                }
                manifest.put("analysis_status",status);
                Files.writeString(folder.resolve("WARNINGS.md"),"# read_haps — " + status + "\n\n"
                        + (warnings.isEmpty() ? "No warnings." : String.join("\n\n",warnings)) + "\n");
                Files.writeString(folder.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
            });
            warnings.forEach(error::println);
            output.println("Review WARNINGS.md and analysis-status.json in " + opts.get("out"));
            return code[0];
        } catch (Exception e) {
            error.println("FAIL2. ANALYSIS FAILED. " + e.getMessage()
                    + ". See read-haps --help and choose a new output directory.");
            return 2;
        }
    }

    private static Path file(Path path,String key) throws IOException {
        if (!Files.isRegularFile(path) || !Files.isReadable(path))
            throw new NoSuchFileException("Missing or unreadable --" + key);
        return path.toAbsolutePath().normalize();
    }

    private static String analyze(Map<String,String> opts,Path dir,Map<String,Object> manifest,
                                  List<String> warnings) throws IOException {
        int qual = integer(opts,"qual",30,0,93);
        int mapq = integer(opts,"mapq",30,0,255);
        int phred = integer(opts,"phred",40,0,Integer.MAX_VALUE);
        int window = integer(opts,"window",1000,0,Integer.MAX_VALUE);
        int minimum = integer(opts,"npairs",10000,0,Integer.MAX_VALUE);
        double threshold = number(opts,"error",0.002);
        float limit = (float)threshold;
        if (!Double.isFinite(threshold) || threshold<0 || threshold>1 || (threshold>0 && limit==0))
            throw new IOException("Use an --error fraction between zero and one representable as a float");
        var settings = new ReadHapsPairs.Settings(qual,mapq,window);
        Path bam = file(Path.of(required(opts,"input")),"input");
        Path index = opts.containsKey("index") ? Path.of(required(opts,"index")) : Path.of(bam+".bai");
        if (!opts.containsKey("index") && !Files.exists(index) && bam.toString().endsWith(".bam"))
            index = Path.of(bam.toString().substring(0,bam.toString().length()-4) + ".bai");
        index = file(index,"index");
        Path markers = file(Path.of(required(opts,"markers")),"markers");
        Path vcf = file(Path.of(required(opts,"vcf")),"vcf");
        var files = Map.of("input",bam,"markers",markers,"index",index,"vcf",vcf);
        var hashes = new TreeMap<String,String>();
        hashes.put("input",(String)((Map<?,?>)manifest.get("input_sha256")).get("input"));
        for (var e : files.entrySet()) if (!hashes.containsKey(e.getKey())) hashes.put(e.getKey(),hash(e.getValue()));
        manifest.put("input_sha256", hashes);
        manifest.put("index",index.toString());
        manifest.put("study","R047");
        manifest.put("reference_commit","763b74eb5b6feabe60819a03841565b473f49a4d");
        manifest.put("settings",Map.of("qual",qual,"mapq",mapq,"phred",phred,"window",window,
                "npairs",minimum,"error",limit,"cigarlen",1));
        if (BlockCompressedInputStream.checkTermination(bam)
                != BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK)
            throw new IOException("Supply a complete BAM with a valid BGZF EOF block");
        ReadHapsSummary summary = new ReadHapsSummary();
        var factory = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.STRICT)
                .enable(SamReaderFactory.Option.VALIDATE_CRC_CHECKSUMS);
        try (SamReader reader = factory.open(SamInputResource.of(bam).index(index));
             var pairs = Files.newBufferedWriter(dir.resolve("pairs.tsv"),StandardOpenOption.CREATE_NEW)) {
            SAMFileHeader header = reader.getFileHeader();
            if (reader.type()!=SamReader.Type.BAM_TYPE || !reader.hasIndex()
                    || header.getSortOrder()!=SAMFileHeader.SortOrder.coordinate)
                throw new IOException("Supply a coordinate-sorted BAM and corresponding BAI");
            var panel = ReadHapsMarkers.load(markers,vcf,phred,header.getSequenceDictionary(),warnings);
            boolean unknown = header.getReadGroups().isEmpty();
            for (var group : header.getReadGroups()) {
                String sample = group.getSample();
                if (sample==null || sample.isBlank()) unknown = true;
                else if (!sample.equals(panel.sample()))
                    throw new IOException("Use one BAM sample with the same identifier as the VCF sample");
            }
            if (unknown) warnings.add("SAMPLE. Incomplete BAM sample metadata. Verify BAM and VCF identity independently.");
            manifest.put("requested_positions",panel.requested());
            manifest.put("selected_markers",panel.selected());
            pairs.write("chrom\tfirst\tsecond\tparity\tnonparity\terror\tincluded\n");
            for (var entry : panel.contigs().entrySet()) {
                if (entry.getValue().size()<2) continue;
                String contig = entry.getKey();
                ReadHapsPairs.scan(reader,contig,entry.getValue(),settings,pair -> {
                    summary.add(pair);
                    pairs.write(contig + "\t" + pair.first() + "\t" + pair.second() + "\t" + pair.parity()
                            + "\t" + pair.nonparity() + "\t" + pair.error() + "\t" + pair.included() + "\n");
                });
            }
        }
        for (var e : files.entrySet())
            if (!hashes.get(e.getKey()).equals(hash(e.getValue())))
                throw new IOException("File changed during analysis. Restore --" + e.getKey());
        manifest.put("included_pairs",summary.included());
        manifest.put("tail_pairs",summary.tail());
        if (opts.containsKey("freemix-percent"))
            summary.study(dir.resolve("study.tsv"),required(opts,"freemix-percent"),warnings);
        return summary.write(dir.resolve("summary.tsv"),minimum,limit,warnings);
    }
}
