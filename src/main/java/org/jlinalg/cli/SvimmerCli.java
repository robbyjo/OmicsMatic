/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** R047 structural variant site merging before joint genotyping. */
public final class SvimmerCli {
    private SvimmerCli() {}

    private static final String HELP = """
            svimmer --input files.txt --chromosomes chr20,chr21 --out NEW
            Merge structural variant sites using svimmer 0.1 rules, one group per chromosome.
            List one plain or gzip/BGZF VCF per line, relative to the list file or absolute.
            Keep file order. Use matching chromosome names on the same reference assembly.
            --max-distance 200         inclusive distance at each endpoint
            --max-size-difference 100  inclusive length difference (-1 selects the source limit)
            --ids false                add original IDs to MERGED_IDS
            --ignore-types false       allow sites of different types in a group
            --join-mode false          retain anchors from file one and join all matching calls
            Inspect merged.vcf, summary.tsv, WARNINGS.md and analysis-status.json.
            SKIP3. Restore missing inputs. FAIL2. Correct the indicated row or option.
            Retry in a new output directory. See docs/literature/catalog-20261220/README.md.
            """;

    public static int run(String[] args, PrintStream output, PrintStream error) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            output.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, Set.of("input","chromosomes","out","max-distance",
                    "max-size-difference","ids","ignore-types","join-mode"));
            var warnings = new ArrayList<String>();
            int[] code = {0};
            externalTransaction(opts, "svimmer", (folder, manifest) -> {
                String status;
                Path result = folder.resolve("merged.vcf");
                Path summary = folder.resolve("summary.tsv");
                try {
                    List<String> chromosomes = List.of(required(opts,"chromosomes").split(",",-1));
                    if (new HashSet<>(chromosomes).size() != chromosomes.size()
                            || chromosomes.stream().anyMatch(s -> s.isBlank()
                            || s.chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c))))
                        throw new IOException("Use a comma-separated list of distinct chromosome names");
                    int distance = integer(opts,"max-distance",200,0,Integer.MAX_VALUE);
                    int size = integer(opts,"max-size-difference",100,-1,Integer.MAX_VALUE);
                    boolean ids = bool(opts,"ids",false);
                    boolean ignore = bool(opts,"ignore-types",false);
                    boolean join = bool(opts,"join-mode",false);
                    Path list = Path.of(required(opts,"input")).toAbsolutePath().normalize();
                    if (!Files.isRegularFile(list) || !Files.isReadable(list))
                        throw new NoSuchFileException("Supply a readable list of VCF files");
                    String listHash = hash(list);
                    List<Path> files = inputs(list);
                    var hashes = new ArrayList<String>();
                    for (Path file : files) hashes.add(hash(file));
                    var stats = SvimmerMerge.merge(files,chromosomes,result,distance,size,ids,ignore,join,warnings);
                    if (!listHash.equals(hash(list))) throw new IOException("Input list changed during merging");
                    for (int i = 0; i < files.size(); i++)
                        if (!hashes.get(i).equals(hash(files.get(i))))
                            throw new IOException("Input VCF " + (i+1) + " changed during merging");
                    manifest.put("study","R047");
                    manifest.put("svimmer_version","0.1");
                    manifest.put("reference_commit","69b6d1078be2acd4eee76c5a032f44a6085bf2c6");
                    manifest.put("tie_order","64-bit CPython 3.12.3 integer pair set");
                    manifest.put("max_distance",distance);
                    manifest.put("max_size_difference",size < 0 ? 400000000 : size);
                    manifest.put("join_mode",join);
                    manifest.put("ignore_types",ignore);
                    manifest.put("ids",ids);
                    manifest.put("ordered_vcf_sha256",hashes);
                    manifest.put("list_sha256",listHash);
                    Files.writeString(summary, "metric\tvalue\ninput_files\t" + files.size()
                            + "\nchromosomes\t" + chromosomes.size() + "\ninput_records\t" + stats.inputRecords()
                            + "\nsites\t" + stats.sites() + "\ntied_sites\t" + stats.ties() + "\n");
                    status = stats.sites() == 0 ? "NO_RESULT" : "completed";
                    if (stats.sites() == 0)
                        warnings.add(0, "NO_RESULT. Check chromosome names, available sites and first-file anchors.");
                } catch (Exception problem) {
                    Files.deleteIfExists(result);
                    Files.deleteIfExists(summary);
                    boolean skip = problem instanceof NoSuchFileException || problem instanceof AccessDeniedException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0,(skip ? "SKIP3. ANALYSIS SKIPPED. " : "FAIL2. ANALYSIS FAILED. ")
                            + problem.getMessage() + ". "
                            + (skip ? "Restore the input list and readable VCFs." : "Check variant fields, coordinates and options.")
                            + " See svimmer --help. Retry in a new directory.");
                }
                manifest.put("analysis_status",status);
                Files.writeString(folder.resolve("WARNINGS.md"),"# Structural variant merging — " + status + "\n\n"
                        + (warnings.isEmpty() ? "No warnings." : String.join("\n\n",warnings)) + "\n");
                Files.writeString(folder.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
            });
            warnings.forEach(error::println);
            output.println("Review WARNINGS.md and analysis-status.json in " + opts.get("out"));
            return code[0];
        } catch (Exception problem) {
            error.println("FAIL2. ANALYSIS FAILED. " + problem.getMessage()
                    + ". See svimmer --help and choose a new output directory.");
            return 2;
        }
    }

    private static List<Path> inputs(Path list) throws IOException {
        var files = new ArrayList<Path>();
        var seen = new HashSet<Path>();
        for (String line : Files.readAllLines(list)) {
            int n = files.size()+1;
            if (line.isBlank() || !line.equals(line.strip()) || line.indexOf('\ufeff') >= 0)
                throw new IOException("Check the path on list line " + n);
            Path file = list.resolveSibling(line).normalize();
            if (!Files.isRegularFile(file) || !Files.isReadable(file))
                throw new NoSuchFileException("Unreadable or unavailable VCF at list line " + n);
            if (Files.isSameFile(file,list) || !seen.add(file.toRealPath()))
                throw new IOException("Repeated input or self-reference at list line " + n);
            files.add(file);
        }
        if (files.isEmpty()) throw new IOException("Empty input list");
        return files;
    }
}
