/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** P054 percentages from numerical input tables. */
public final class SinglemCli {
    private SinglemCli() {}

    private static final String HELP = """
            singlem appraise --markers markers.tsv --counts counts.tsv --out NEW
            Use the full marker/domain panel and preclassified sample, marker, taxonomy, coverage, status rows.
            singlem recovery --appraisal appraisal.tsv --out NEW
            Pool the binned and missing counts across both domains per sample.
            singlem known --profiles profiles.tsv --samples samples.tsv --out NEW
            Calculate species percentages from absolute condensed profiles and flat_name, after_total_bases metadata.
            WARNING. Supply tab-separated files. Check WARNINGS.md for exclusions and undefined results.
            SKIP3. Restore missing inputs and retry in a new directory. All three commands run in Java.
            FAIL2. Check input formats, sample labels and settings. Retry in a new directory.
            See docs/literature/singlem.md for the input contracts and validation scope.
            """;

    public static int run(String[] args) { return run(args, System.out, System.err); }

    public static int run(String[] args, PrintStream output, PrintStream error) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            output.print(HELP);
            return 0;
        }
        try {
            Set<String> keys = switch (args[0]) {
                case "appraise" -> Set.of("markers", "counts", "out");
                case "known" -> Set.of("profiles", "samples", "out");
                case "recovery" -> Set.of("appraisal", "out");
                default -> throw new IllegalArgumentException("Choose singlem appraise, recovery or known");
            };
            var opts = options(Arrays.copyOfRange(args, 1, args.length), keys);
            var warnings = new ArrayList<String>();
            int[] code = {0};
            externalTransaction(opts, "singlem-" + args[0], (folder, manifest) -> {
                String status;
                Path results = Files.createDirectory(folder.resolve("results"));
                try {
                    var inputs = new LinkedHashMap<Path,String>();
                    long rows = switch (args[0]) {
                        case "appraise" -> SinglemAppraise.calculate(input(inputs, Path.of(required(opts, "markers"))),
                                input(inputs, Path.of(required(opts, "counts"))), results, warnings);
                        case "known" -> SinglemKnown.calculate(input(inputs, Path.of(required(opts, "profiles"))),
                                input(inputs, Path.of(required(opts, "samples"))), results, warnings);
                        default -> SinglemRecovery.calculate(input(inputs, Path.of(required(opts, "appraisal"))),
                                results, warnings);
                    };
                    var hashes = new LinkedHashMap<String,String>();
                    for (var e : inputs.entrySet()) {
                        if (!hash(e.getKey()).equals(e.getValue()))
                            throw new IOException("Input changed during analysis. Restore stable inputs " + e.getKey());
                        hashes.put(e.getKey().toString(), e.getValue());
                    }
                    manifest.put("input_sha256", hashes);
                    manifest.put("estimable_samples", rows);
                    status = rows == 0 ? "NO_RESULT" : "completed";
                    if (rows == 0 && warnings.stream().noneMatch(w -> w.startsWith("NO_RESULT")))
                        warnings.add(0, "NO_RESULT. No eligible samples. Check input coverage and sample identifiers.");
                } catch (Exception problem) {
                    boolean skip = problem instanceof NoSuchFileException || problem instanceof AccessDeniedException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0, (skip ? "SKIP3. ANALYSIS SKIPPED. " : "FAIL2. ANALYSIS FAILED. ")
                            + problem.getMessage() + ". "
                            + (skip ? "Restore readable input tables." : "Check files, identifiers and options.")
                            + " See singlem --help. Retry in a new directory.");
                }
                if (code[0] == 0) {
                    try (var stream = Files.list(results)) {
                        for (Path item : stream.toList()) Files.move(item, folder.resolve(item.getFileName()));
                    }
                }
                removeTree(results);
                manifest.put("analysis_status", status);
                Files.writeString(folder.resolve("WARNINGS.md"), "# singlem " + args[0] + " — " + status + "\n\n"
                        + (warnings.isEmpty() ? "No warnings." : String.join("\n\n", warnings)) + "\n");
                Files.writeString(folder.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
            });
            warnings.forEach(error::println);
            output.println("Review WARNINGS.md and analysis-status.json in " + opts.get("out"));
            return code[0];
        } catch (Exception problem) {
            error.println("FAIL2. ANALYSIS FAILED. " + problem.getMessage()
                    + ". See singlem --help and choose a new output directory.");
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
