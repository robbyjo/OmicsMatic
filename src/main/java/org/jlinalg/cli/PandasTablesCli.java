/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** Native table operations from the P011, P209 and R046 study analyses. */
public final class PandasTablesCli {
    private PandasTablesCli() {}

    private static final String HELP = """
            pandas-tables breakpoints --breakpoints calls.tsv --read-cells reads.csv.gz --out NEW
                [--bins 10kb_bin_info.csv] [--ta-repeats TA_repeats_hg19.bed]
            P011. Join distinct read and cell support with predictions and condition labels
            for the four original libraries. Supply the matching annotations for complete results.

            pandas-tables interpolate --map knots.tsv --out NEW [--step 0.02] [--telocut 2]
            P209. Supply a headerless, four-column chrom, rsid, cM, bp map. Follow with
            tskibd count-grid --segments segments.ibd --map map.tsv --out NEW per chromosome.

            pandas-tables atlas --atlas reference.h5ad --out NEW [--min-cells 10] [--min-samples 2]
            R046. Count samples by cell type before and after the age filter. Use categorical
            obs fields level_1_annot, level_2_annot, sampleID and age_unified.

            These commands use Java. They need no Python environment. Check WARNINGS.md
            and analysis-status.json first. SKIP3 means restore the missing input.
            FAIL2 means check the stated options or data. Always retry in a new directory.
            See docs/literature/pandas-tables/README.md.
            """;

    private enum Operation {
        BREAKPOINTS("P011", List.of("breakpoints", "read-cells"), List.of("bins", "ta-repeats")),
        INTERPOLATE("P209", List.of("map"), List.of(), "step", "telocut"),
        ATLAS("R046", List.of("atlas"), List.of(), "min-cells", "min-samples");

        final String study;
        final List<String> inputs;
        final List<String> optional;
        final Set<String> allowed = new HashSet<>(Set.of("out"));

        Operation(String study, List<String> inputs, List<String> optional, String... options) {
            this.study = study;
            this.inputs = inputs;
            this.optional = optional;
            allowed.addAll(inputs);
            allowed.addAll(optional);
            allowed.addAll(Arrays.asList(options));
        }

        static Operation parse(String name) {
            for (var op : values()) if (op.name().toLowerCase(Locale.ROOT).equals(name)) return op;
            throw new IllegalArgumentException("Choose breakpoints, interpolate or atlas");
        }

        Map<String, String> hashes(Map<String, String> opts) throws IOException {
            var paths = new ArrayList<>(inputs);
            for (var name : optional) if (opts.containsKey(name)) paths.add(name);
            var hashes = new LinkedHashMap<String, String>();
            for (var name : paths) {
                Path file = Path.of(required(opts, name));
                if (!Files.isRegularFile(file) || !Files.isReadable(file))
                    throw new NoSuchFileException("Supply a readable --" + name + " file at " + file);
                hashes.put(name, hash(file));
            }
            return hashes;
        }
    }

    public static int run(String[] args) { return run(args, System.out, System.err); }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var op = Operation.parse(args[0]);
            var opts = options(Arrays.copyOfRange(args, 1, args.length), op.allowed);
            var warnings = new ArrayList<String>();
            int[] code = {0};
            externalTransaction(opts, "pandas-tables", (folder, manifest) -> {
                manifest.put("mode", args[0]);
                manifest.put("study", op.study);
                String status;
                Path dir = Files.createDirectory(folder.resolve("pending"));
                try {
                    var source = op.hashes(opts);
                    manifest.put("input_sha256", source);
                    switch (op) {
                        case BREAKPOINTS -> PandasBreakpoints.calculate(opts, dir, manifest, warnings);
                        case INTERPOLATE -> PandasMap.calculate(opts, dir, manifest, warnings);
                        case ATLAS -> PandasAtlas.calculate(opts, dir, manifest, warnings);
                    }
                    if (!source.equals(op.hashes(opts))) throw new IOException("An input changed during analysis");
                    boolean empty = op == Operation.INTERPOLATE && ((Number) manifest.get("output_rows")).longValue() == 0;
                    status = empty ? "NO_RESULT" : "completed";
                    if (empty) warnings.add(0, "NO_RESULT. Check the map extent, step and end trimming.");
                } catch (Exception problem) {
                    boolean skip = problem instanceof NoSuchFileException;
                    status = skip ? "skipped" : "failed";
                    code[0] = skip ? 3 : 2;
                    warnings.add(0, (skip ? "SKIP3. ANALYSIS SKIPPED. " : "FAIL2. ANALYSIS FAILED. ")
                            + problem.getMessage() + ". "
                            + (skip ? "Restore the named input file." : "Check the input layout and options.")
                            + " See pandas-tables --help. Retry in a new directory.");
                }
                if (code[0] == 0) {
                    try (var files = Files.list(dir)) {
                        for (var p : files.toList()) Files.move(p, folder.resolve(p.getFileName()));
                    }
                }
                removeTree(dir);
                manifest.put("analysis_status", status);
                Files.writeString(folder.resolve("WARNINGS.md"), "# " + op.study + " table analysis — " + status
                        + "\n\n" + (warnings.isEmpty() ? "No warnings." : String.join("\n\n", warnings)) + "\n");
                Files.writeString(folder.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in " + opts.get("out"));
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. ANALYSIS FAILED. " + e.getMessage()
                    + ". Check pandas-tables --help and choose a fresh output directory.");
            return 2;
        }
    }
}
