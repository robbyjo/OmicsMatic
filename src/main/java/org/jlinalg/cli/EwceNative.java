/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Native, same-species EWCE for a prepared, explicitly ordered specificity matrix. */
final class EwceNative {
    static final String HELP = """
            ewce enrich --specificity MATRIX.tsv[.gz] --hits GENES.txt --out FRESH_DIR
              [--background GENES.txt] [--reps 100] [--seed 1] [--level 1] [--min-genes 4]
              [--mtc BH|fdr|holm|bonferroni|none] [--sort true|false] [--bootstrap-sums true|false]
              [--draws REPLICATES.tsv]
            The first matrix column is gene or hgnc_symbol, followed by prepared cell-type specificities.
            Lists contain one exact identifier per line without a header. The default universe is the matrix.
            Draw replay takes one row per replicate, one tab-separated gene per eligible hit, without a header.
            ewce adjust-study --input TABLE.tsv[.gz] --out FRESH_DIR
            Supply raw p across the complete set of cell types and gene lists per dataset and region.
            Use ewce run for original CTD preparation, orthology and matched-control generation.
            """;
    private static final Set<String> OPTIONS = Set.of("specificity", "hits", "background", "out", "seed", "level",
            "reps", "mtc", "min-genes", "sort", "bootstrap-sums", "draws");

    private EwceNative() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        Map<String,String> options = null;
        try {
            boolean adjust = args[0].equals("adjust-study");
            options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), adjust ? Set.of("input","out") : OPTIONS);
            Map<String,String> parsed = options;
            FollowupSupport.transaction(options, "ewce-" + args[0], (directory, manifest) -> {
                if (adjust) EwceStudyAdjustment.run(parsed, directory, manifest);
                else analyse(parsed, directory, manifest, err);
            });
            out.println("EWCE " + args[0] + " completed in " + options.get("out"));
            return 0;
        } catch (Exception failure) {
            boolean missing = failure instanceof NoSuchFileException;
            String status = missing ? "skipped" : "failed";
            String action = missing ? "Supply the named local input, then rerun with a fresh output directory."
                    : "Check the input dimensions, gene identifiers and options, then rerun with a fresh output directory.";
            String message = "EWCE ANALYSIS " + status.toUpperCase(Locale.ROOT) + " — " + failure.getMessage() + "\n" + action;
            err.println(message);
            if (options != null && options.containsKey("out")) {
                try {
                    if (!Files.exists(Path.of(options.get("out"))))
                        FollowupSupport.transaction(Map.of("out",options.get("out")), "ewce-" + args[0], (dir, manifest) -> {
                            manifest.put("analysis_status", status);
                            manifest.put("required_action", action);
                            Files.writeString(dir.resolve("WARNINGS.md"), "# " + message + "\n");
                            status(dir, status);
                        });
                } catch (Exception diagnostic) {
                    err.println("Could not write the diagnostic bundle: " + diagnostic.getMessage());
                }
            }
            return missing ? 3 : 2;
        }
    }

    private static void analyse(Map<String,String> opts, Path dir, Map<String,Object> manifest, PrintStream err) throws IOException {
        int reps = FollowupSupport.integer(opts, "reps", 100, 1, Integer.MAX_VALUE);
        int seed = FollowupSupport.integer(opts, "seed", 1, Integer.MIN_VALUE + 1, Integer.MAX_VALUE);
        int level = FollowupSupport.integer(opts, "level", 1, 1, Integer.MAX_VALUE);
        int minimum = FollowupSupport.integer(opts, "min-genes", 4, 1, Integer.MAX_VALUE);
        boolean save = FollowupSupport.bool(opts, "bootstrap-sums", false);
        boolean sort = FollowupSupport.bool(opts, "sort", true);
        if (opts.containsKey("draws") && opts.containsKey("seed"))
            throw new IllegalArgumentException("A supplied draw matrix determines the samples; omit --seed for replay");
        Path spec = Path.of(FollowupSupport.required(opts, "specificity"));
        Path hitFile = Path.of(FollowupSupport.required(opts, "hits"));
        Path backgroundFile = opts.containsKey("background") ? Path.of(opts.get("background")) : null;
        Path replay = opts.containsKey("draws") ? Path.of(opts.get("draws")) : null;
        Map<String,String> hashes = new LinkedHashMap<>();
        for (String key : List.of("specificity","hits","background","draws")) {
            if (opts.containsKey(key)) hashes.put(key, FollowupSupport.hash(Path.of(opts.get(key))));
        }
        manifest.put("input_sha256", hashes);
        Set<String> background = backgroundFile == null ? null : EwceMatrix.genes(backgroundFile);
        Set<String> hits = EwceMatrix.genes(hitFile);
        EwceMatrix matrix = EwceMatrix.read(spec, background);
        Set<String> admittedBackground = background == null ? matrix.indices().keySet() : background;
        int inBackground = 0;
        List<Integer> eligible = new ArrayList<>();
        try (BufferedWriter audit = Files.newBufferedWriter(dir.resolve("hit-membership.tsv"))) {
            audit.write("gene\tstatus\n");
            for (String gene : hits) {
                String state = "absent_from_background";
                if (admittedBackground.contains(gene)) {
                    inBackground++;
                    Integer index = matrix.indices().get(gene);
                    state = index == null ? "absent_from_specificity" : "included";
                    if (index != null) eligible.add(index);
                }
                FollowupSupport.row(audit, new String[]{gene, state});
            }
        }
        if (inBackground < minimum) throw new IllegalArgumentException("Only " + inBackground + " unique hits in background; --min-genes is " + minimum);
        List<String> warnings = new ArrayList<>();
        if (background == null) warnings.add("The prepared specificity matrix defines the background. Supply --background to use the study's eligibility list.");
        if (eligible.size() != hits.size()) warnings.add(eligible.size() + " of " + hits.size()
                + " distinct hit identifiers entered the test. See hit-membership.tsv and verify the species and gene naming scheme.");
        EwceEnrichment enrichment = new EwceEnrichment(matrix, eligible.stream().mapToInt(Integer::intValue).toArray());
        enrichment.bootstrap(reps, seed, replay, save ? dir.resolve("bootstrap-sums.tsv") : null);
        enrichment.write(dir, level, opts.getOrDefault("mtc","BH"), sort, warnings);
        manifest.put("source_profile", "EWCE 1.16.0, prepared specificity, one annotation level");
        manifest.put("eligible_genes", matrix.rows().length);
        manifest.put("unique_input_hits", hits.size());
        manifest.put("hits_in_background", inBackground);
        manifest.put("eligible_hits", eligible.size());
        manifest.put("cell_types", matrix.cells().length);
        manifest.put("replicates", reps);
        manifest.put("draw_method", replay == null ? "R Mersenne-Twister, rejection sampling without replacement" : "explicit replicate gene lists");
        if (replay == null) manifest.put("seed", seed);
        String state = warnings.isEmpty() ? "completed" : "completed-with-warnings";
        manifest.put("analysis_status", state);
        manifest.put("warnings", warnings);
        status(dir, state);
        if (!warnings.isEmpty()) {
            Files.writeString(dir.resolve("WARNINGS.md"), "# EWCE analysis warnings\n\n- " + String.join("\n- ",warnings) + "\n");
            for (String warning : warnings) err.println("EWCE WARNING — " + warning);
        }
    }

    private static void status(Path directory, String status) throws IOException {
        Files.writeString(directory.resolve("analysis-status.json"), "{\"status\":\"" + status + "\"}\n");
    }
}
