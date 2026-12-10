/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SamFiles;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class AtaqvCli {
    private AtaqvCli() {}
    static final String HELP = """
        ataqv metrics --bam FILE [--organism human] [--peaks BED] [--tss BED]
            [--exclude BED ...] [--ignore-read-groups] [--name NAME] [--tss-extension 1000]
            [--autosomes FILE] [--mitochondrion chrM] --out NEW
        Native ataqv 1.0.0 read, fragment and peak metrics for a duplicate-marked BAM.
        TSS enrichment requires a coordinate index. The profile pools reads across groups.
        Output includes metrics.tsv, peaks.tsv, fragment-lengths.tsv, mapq.tsv and,
        when requested, tss-profile.tsv. The frip column counts HQAA peak assignments
        per high-quality autosomal alignment. Overlapping peaks can count a read twice.
        """;
    private static final Set<String> OPTIONS = Set.of("bam","organism","peaks","tss","name","tss-extension",
            "autosomes","autosomal-reference-file","mitochondrion","mitochondrial-reference-name","out");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || help(args[0])) { out.print(HELP); out.print(AtaqvOriginal.HELP); return 0; }
        String[] tail = Arrays.copyOfRange(args, 1, args.length);
        if (args[0].equals("qc-original") || args[0].equals("report-original"))
            return AtaqvOriginal.run(args[0], tail, out, err);
        if (!args[0].equals("metrics")) { err.println("FAIL2. Unknown operation " + args[0] + ". See ataqv --help."); return 2; }
        if (tail.length == 0 || tail.length == 1 && help(tail[0])) { out.print(HELP); return 0; }
        try {
            var rest = new ArrayList<String>();
            var exclusions = new ArrayList<Path>();
            boolean ignore = false;
            for (int i = 0; i < tail.length; i++) {
                if (tail[i].equals("--ignore-read-groups")) {
                    if (ignore) throw new IllegalArgumentException("Duplicate --ignore-read-groups");
                    ignore = true;
                } else if (tail[i].equals("--exclude")) {
                    if (++i >= tail.length || tail[i].startsWith("--")) throw new IllegalArgumentException("--exclude requires a BED file");
                    exclusions.add(Path.of(tail[i]));
                } else rest.add(tail[i]);
            }
            var opts = FollowupSupport.options(rest.toArray(String[]::new), OPTIONS);
            boolean pool = ignore;
            return VariantScoreAnalysis.execute("ataqv", "metrics", opts, out, err,
                    (dir, meta, warnings) -> calculate(opts, exclusions, pool, dir, meta, warnings));
        } catch (IllegalArgumentException e) { err.println("FAIL2. " + e.getMessage() + ". See ataqv metrics --help."); return 2; }
    }

    private static boolean help(String arg) { return Set.of("--help","-h","help").contains(arg); }

    private static String option(Map<String,String> opts, String primary, String alias) {
        if (opts.containsKey(primary) && opts.containsKey(alias))
            throw new IllegalArgumentException("Supply only one of --" + primary + " and --" + alias);
        return opts.getOrDefault(primary, opts.get(alias));
    }

    private static void calculate(Map<String,String> opts, List<Path> exclusions, boolean pool, Path dir,
                                  Map<String,Object> meta, List<String> warnings) throws IOException {
        if (!opts.containsKey("bam")) throw new IOException("Supply the duplicate-marked alignment with --bam");
        var inputs = new LinkedHashMap<String,Path>();
        Path bam = Path.of(opts.get("bam"));
        inputs.put("bam", bam);
        Path peaks = opts.containsKey("peaks") ? Path.of(opts.get("peaks")) : null;
        Path tss = opts.containsKey("tss") ? Path.of(opts.get("tss")) : null;
        String organism = opts.getOrDefault("organism", "human");
        String refFile = option(opts, "autosomes", "autosomal-reference-file");
        Path ref = refFile == null ? null : Path.of(refFile);
        String mitochondrial = option(opts, "mitochondrion", "mitochondrial-reference-name");
        if (mitochondrial == null) mitochondrial = "chrM";
        if (ref != null) inputs.put("autosomes", ref);
        if (peaks != null) inputs.put("peaks", peaks);
        for (int i = 0; i < exclusions.size(); i++) inputs.put("exclude_" + (i + 1), exclusions.get(i));
        if (tss == null && opts.containsKey("tss-extension")) throw new IOException("--tss-extension requires --tss");
        int extension = FollowupSupport.integer(opts, "tss-extension", 1000, 50, (Integer.MAX_VALUE - 3) / 2);
        if (tss != null) {
            inputs.put("tss", tss);
            Path index = SamFiles.findIndex(bam);
            if (index == null) throw new VariantScoreAnalysis.Unavailable("TSS enrichment requires a coordinate-sorted BAM and its matching index. Run samtools index on " + bam);
            inputs.put("bam_index", index);
        }
        var hashes = new LinkedHashMap<String,String>();
        for (var entry : inputs.entrySet()) {
            if (!Files.isRegularFile(entry.getValue())) throw new VariantScoreAnalysis.Unavailable("Supply a readable " + entry.getKey() + " file at " + entry.getValue());
            hashes.put(entry.getKey(), FollowupSupport.hash(entry.getValue()));
        }
        meta.put("input_sha256", hashes);
        meta.put("source_version", "ataqv 1.0.0");
        meta.put("organism", organism);
        meta.put("mitochondrion", mitochondrial);
        meta.put("ignore_read_groups", pool);
        var autosomes = AtaqvMetrics.autosomes(organism, ref);
        var result = AtaqvMetrics.collect(bam, peaks, exclusions, autosomes, mitochondrial, opts.get("name"), pool);
        warnings.addAll(result.warnings());
        Double score = null;
        if (tss != null) {
            score = AtaqvTss.calculate(bam, tss, exclusions, autosomes, extension, dir, meta, warnings);
            meta.put("tss_grouping", "all qualifying alignments across read groups");
        }
        result.write(dir, score);
        for (var entry : inputs.entrySet()) {
            if (!hashes.get(entry.getKey()).equals(FollowupSupport.hash(entry.getValue())))
                throw new IOException("Input changed during analysis: " + entry.getValue());
        }
    }
}
