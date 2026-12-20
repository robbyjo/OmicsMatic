/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** P054 abundance estimates from existing sketches or the published relative-abundance table. */
public final class SylphCli {
    private SylphCli() {}

    private static final String HELP = """
            sylph profile --sylph /path/to/sylph --database catalog.syldb --samples samples.tsv --out NEW
                [--threads 1] [--timeout 86400]
            Run sylph 0.6.1 with its default profile settings on prepared sample sketches.
            Give a tab-separated sheet with header sample_file and sketch, one .sylsp per row.
            Use the embedded sample name or original filename. Resolve paths relative to the sheet.
            sylph clusters --matrix MFD_SRnodrep_tax_relative_abundance.tsv --groups mags_shallow_all.tsv --out NEW
            Sum the positive strain percentages by secondary cluster and sample in Java.
            WARNING. Keep taxonomic and sequence percentages separate. Inspect WARNINGS.md.
            SKIP3. Restore missing inputs or install the trusted 0.6.1 release locally.
            FAIL2. Check input formats, sample labels and settings. Retry in a new directory.
            See docs/literature/sylph.md for the input contracts and validation scope.
            """;

    public static int run(String[] args) { return run(args, System.out, System.err); }

    public static int run(String[] args, PrintStream output, PrintStream error) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            output.print(HELP);
            return 0;
        }
        try {
            boolean profile = switch (args[0]) {
                case "profile" -> true;
                case "clusters" -> false;
                default -> throw new IllegalArgumentException("Choose sylph profile or sylph clusters");
            };
            var opts = options(Arrays.copyOfRange(args, 1, args.length), profile
                    ? Set.of("sylph", "database", "samples", "threads", "timeout", "out")
                    : Set.of("matrix", "groups", "out"));
            var warnings = new ArrayList<String>();
            int[] code = {0};
            externalTransaction(opts, "sylph-" + args[0], (folder, manifest) -> {
                String status;
                Path results = Files.createDirectory(folder.resolve("results"));
                try {
                    var inputs = new LinkedHashMap<Path,String>();
                    long rows;
                    if (profile) {
                        rows = SylphRuntime.run(opts, inputs, results, manifest, warnings);
                    } else {
                        Path matrix = input(inputs, Path.of(required(opts, "matrix")));
                        Path groups = input(inputs, Path.of(required(opts, "groups")));
                        rows = SylphClusters.aggregate(matrix, groups, results, warnings);
                    }
                    var hashes = new LinkedHashMap<String,String>();
                    for (var e : inputs.entrySet()) {
                        if (!hash(e.getKey()).equals(e.getValue()))
                            throw new IOException("Input changed during analysis. Restore stable inputs " + e.getKey());
                        hashes.put(e.getKey().toString(), e.getValue());
                    }
                    manifest.put("input_sha256", hashes);
                    manifest.put("rows", rows);
                    status = rows == 0 ? "NO_RESULT" : "completed";
                    if (rows == 0) warnings.add(0, "NO_RESULT. No positive matches. Check the sample report and input coverage.");
                } catch (Exception problem) {
                    boolean skip = problem instanceof NoSuchFileException || problem instanceof AccessDeniedException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0, (skip ? "SKIP3. ANALYSIS SKIPPED. " : "FAIL2. ANALYSIS FAILED. ")
                            + problem.getMessage() + ". "
                            + (skip ? "Restore readable inputs and required programs." : "Check files, identifiers and options.")
                            + " See sylph --help. Retry in a new directory.");
                    if (problem instanceof InterruptedException) Thread.currentThread().interrupt();
                }
                if (code[0] == 0) {
                    try (var stream = Files.list(results)) {
                        for (Path item : stream.toList()) Files.move(item, folder.resolve(item.getFileName()));
                    }
                }
                removeTree(results);
                manifest.put("analysis_status", status);
                Files.writeString(folder.resolve("WARNINGS.md"), "# sylph " + args[0] + " — " + status + "\n\n"
                        + (warnings.isEmpty() ? "No warnings." : String.join("\n\n", warnings)) + "\n");
                Files.writeString(folder.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
            });
            warnings.forEach(error::println);
            output.println("Review WARNINGS.md and analysis-status.json in " + opts.get("out"));
            return code[0];
        } catch (Exception problem) {
            error.println("FAIL2. ANALYSIS FAILED. " + problem.getMessage()
                    + ". See sylph --help and choose a new output directory.");
            return 2;
        }
    }

    static Path input(Map<Path,String> inputs, Path file) throws IOException {
        Path path = file.toAbsolutePath().normalize();
        if (!Files.isRegularFile(path) || !Files.isReadable(path))
            throw new NoSuchFileException("Supply a readable file at " + path);
        if (Files.size(path) == 0) throw new IOException("Empty input " + path);
        if (inputs.containsKey(path)) throw new IOException("Repeated input " + path);
        inputs.put(path, hash(path));
        return path;
    }
}
