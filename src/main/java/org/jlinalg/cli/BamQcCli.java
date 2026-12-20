/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Per-read-group sequencing QC before merging human genome lanes (R047). */
public final class BamQcCli {
    private BamQcCli() {}

    private static final String HELP = """
            bamqc counts --input sorted.bam [--chromosomes chr1,chr2] --out NEW
            bamqc assess --input summary.tsv --out NEW
            bamqc run --input sorted.bam --reference genome.fa --out NEW
                --bamqualcheck PATH --summary-script PATH --python PATH
                [--chromosomes chr1,chr2] [--timeout-seconds 3600]
            counts computes 13 lane counters in Java. Default chromosomes are chr1 through chr22.
            assess applies R047 Table S24 to a 57-column bamqc_summary.py -t report.
            run requires a trusted local deCODE BamQC v1.0.0 build, its unmodified summary
            script, Python 3 with SciPy, and matching uncompressed FASTA in BAM contig order.
            Review WARNINGS.md and analysis-status.json. Resolve any REVIEW or EXCLUDE
            in lanes.tsv before merging. metrics.tsv explains the 42 measured rules.
            SKIP3. Restore missing inputs or install dependencies. FAIL2. Correct the
            reported problem. Retry with a fresh output directory.
            See docs/literature/catalog-20261220/README.md for input restrictions.
            """;

    public static int run(String[] args, PrintStream output, PrintStream error) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            output.print(HELP);
            return 0;
        }
        try {
            String mode = args[0];
            var allowed = switch (mode) {
                case "counts" -> Set.of("input","out","chromosomes");
                case "assess" -> Set.of("input","out");
                case "run" -> Set.of("input","out","chromosomes","reference","bamqualcheck",
                        "summary-script","python","timeout-seconds");
                default -> throw new IllegalArgumentException("Choose counts, assess or run");
            };
            var opts = options(Arrays.copyOfRange(args,1,args.length), allowed);
            var warnings = new ArrayList<String>();
            int[] code = {0};
            externalTransaction(opts, "bamqc", (folder, manifest) -> {
                manifest.put("mode", mode);
                manifest.put("study", "R047 Table S24");
                manifest.put("reference_commit", "99e7fee4f9325f960c5df7d980d40149301f4ca3");
                Path results = Files.createDirectory(folder.resolve("results"));
                String status;
                try {
                    int lanes = analyze(mode, opts, results, manifest, warnings);
                    status = lanes == 0 ? "no_result" : "completed";
                    manifest.put("lanes", lanes);
                    try (var paths = Files.list(results)) {
                        for (Path file : paths.toList()) Files.move(file, folder.resolve(file.getFileName()));
                    }
                } catch (Exception problem) {
                    if (problem instanceof InterruptedException) Thread.currentThread().interrupt();
                    boolean skip = problem instanceof Missing;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.clear();
                    warnings.add((skip ? "SKIP3. ANALYSIS SKIPPED. " : "FAIL2. ANALYSIS FAILED. ")
                            + Objects.toString(problem.getMessage(),problem.getClass().getSimpleName())
                            + ". See bamqc --help and retry in a new directory.");
                    for (String name : List.of("counts.tsv","report.bamqc","summary.tsv","lanes.tsv","metrics.tsv"))
                        Files.deleteIfExists(folder.resolve(name));
                } finally {
                    removeTree(results);
                }
                manifest.put("analysis_status",status);
                Files.writeString(folder.resolve("WARNINGS.md"),"# BamQC " + mode + " — " + status + "\n\n"
                        + (warnings.isEmpty() ? "No warnings." : String.join("\n\n",warnings)) + "\n");
                Files.writeString(folder.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
            });
            warnings.forEach(error::println);
            output.println("Review WARNINGS.md and analysis-status.json in " + opts.get("out"));
            return code[0];
        } catch (Exception problem) {
            error.println("FAIL2. ANALYSIS FAILED. " + problem.getMessage()
                    + ". See bamqc --help and choose a new output directory.");
            return 2;
        }
    }

    static final class Missing extends IOException {
        private static final long serialVersionUID = 1L;
        Missing(String action) { super(action); }
    }

    static Path need(Map<String,String> opts, String key, boolean executable) throws IOException {
        String value = opts.get(key);
        Path path = value == null ? null : Path.of(value).toAbsolutePath().normalize();
        if (path == null || !Files.isRegularFile(path) || !Files.isReadable(path)
                || (executable && !Files.isExecutable(path)))
            throw new Missing("Supply a readable " + (executable ? "executable " : "file ") + "for --" + key
                    + (key.equals("bamqualcheck") || key.equals("summary-script")
                        ? " from a local deCODE BamQC v1.0.0 installation" : ""));
        return path;
    }

    private static int analyze(String mode, Map<String,String> opts, Path dir,
                               Map<String,Object> manifest, List<String> warnings) throws Exception {
        Path input = need(opts, "input", false);
        Path summary = input;
        List<BamQcCounts.Lane> lanes = List.of();
        if (!mode.equals("assess")) {
            List<String> chroms = opts.containsKey("chromosomes")
                    ? List.of(required(opts,"chromosomes").split(",",-1))
                    : java.util.stream.IntStream.rangeClosed(1,22).mapToObj(i -> "chr" + i).toList();
            if (new HashSet<>(chroms).size() != chroms.size() || chroms.stream().anyMatch(name ->
                    name.isBlank() || name.startsWith("-") ||
                    name.chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c))))
                throw new IOException("Use distinct comma-separated chromosome names");
            manifest.put("chromosomes", chroms);
            if (mode.equals("run")) {
                lanes = BamQcOriginal.execute(opts, dir, input, chroms, manifest, warnings);
                summary = dir.resolve("summary.tsv");
            } else {
                lanes = BamQcCounts.count(input,chroms,warnings);
                warnings.add("COUNTS ONLY. Use bamqc run or assess for pre-merge lane decisions.");
            }
            BamQcCounts.write(lanes, dir.resolve("counts.tsv"));
        }
        int n = lanes.size();
        if (!mode.equals("counts")) {
            var decisions = BamQcLaneReview.review(summary,dir.resolve("lanes.tsv"),dir.resolve("metrics.tsv"),warnings);
            if (mode.equals("run")) {
                var expected = new HashSet<List<String>>();
                for (var lane : lanes) expected.add(List.of(lane.sample(),lane.lane()));
                for (var lane : decisions)
                    if (!expected.remove(List.of(lane.sample(),lane.lane())))
                        throw new IOException("Unexpected lane in the upstream summary");
                if (!expected.isEmpty()) throw new IOException("Incomplete upstream lane summary");
            }
            n = decisions.size();
        }
        if (!hash(input).equals(((Map<?,?>)manifest.get("input_sha256")).get("input")))
            throw new IOException("Input changed during analysis. Use a stable copy");
        return n;
    }
}
