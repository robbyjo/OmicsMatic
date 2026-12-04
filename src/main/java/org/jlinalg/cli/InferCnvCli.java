/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

/** Expression-based copy-number inference using an exact original Broad/Bioconductor release. */
final class InferCnvCli {
    private static final Set<String> OPTIONS = Set.of("counts", "annotations", "gene-order", "reference-groups",
            "all-cells-reference", "format", "features", "cells", "out", "edition", "rscript", "r-library",
            "cutoff", "cluster-by-groups", "denoise", "hmm", "hmm-type", "threads", "window-length",
            "analysis-mode", "min-cells-per-gene", "bayes-max-p-normal", "no-plot", "seed", "scipen", "export-expression");
    private static final String HELP = """
            infercnv --counts GENES_BY_CELLS.tsv[.gz] --annotations CELL_GROUP.tsv --gene-order POSITIONS.tsv
              (--reference-groups LABELS.txt | --all-cells-reference true) --out NEW_DIR
              [--edition 1.14.2|1.3.3] [--format tsv|mtx --features GENES.txt --cells BARCODES.txt]
              [--cutoff X] [--cluster-by-groups true|false] [--denoise true|false] [--hmm true|false]
              [--hmm-type i6|i3] [--analysis-mode samples|subclusters|cells] [--threads N]
              [--window-length N] [--min-cells-per-gene N] [--bayes-max-p-normal 0..1]
              [--no-plot true|false] [--seed N] [--scipen N] [--export-expression true|false] [--rscript FILE] [--r-library DIR]
            Counts are genes by cells. Matrix Market requires an ordered one-column file per axis.
            Annotation rows contain cell and group. Gene-order rows contain gene, chromosome, start and end.
            Both files are headerless. Reference labels are listed one per line. All-cells mode passes NULL.
            Unspecified analysis settings use the selected package defaults. Both editions default to HMM off.
            Inspect results/upstream, genes.tsv, cells.tsv and runtime.json. WARNINGS.md describes required actions.
            """;

    private InferCnvCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, OPTIONS);
            int[] status = {0};
            externalTransaction(opts, "infercnv", (dir, manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                try {
                    status[0] = analyze(opts, dir, work, manifest);
                } catch (IOException | IllegalArgumentException failure) {
                    status[0] = warn(dir, manifest, 2, failure.getMessage());
                } finally {
                    if (status[0] == 2) retainIncomplete(work.resolve("results/upstream"), dir, manifest);
                    PredictDbTraining.remove(work);
                }
                Path warnings = dir.resolve("WARNINGS.md");
                if (Files.isRegularFile(warnings)) err.print(Files.readString(warnings));
            });
            if (status[0] == 0) out.println("inferCNV products written to " + opts.get("out") + "/results");
            return status[0];
        } catch (InterruptedException failure) {
            Thread.currentThread().interrupt();
            err.println("ERROR. inferCNV was interrupted. Rerun in a new output directory.");
        } catch (Exception failure) {
            err.println("ERROR. " + failure.getMessage());
        }
        return 2;
    }

    private static int analyze(Map<String,String> opts, Path dir, Path work, Map<String,Object> manifest)
            throws IOException, InterruptedException {
        String edition = opts.getOrDefault("edition", "1.14.2");
        if (!Set.of("1.3.3", "1.14.2").contains(edition))
            throw new IllegalArgumentException("Choose inferCNV edition 1.3.3 or 1.14.2.");
        String format = opts.getOrDefault("format", "tsv");
        if (!Set.of("tsv", "mtx").contains(format))
            throw new IllegalArgumentException("Choose tsv or mtx for --format.");
        if (format.equals("tsv") && (opts.containsKey("features") || opts.containsKey("cells")))
            throw new IllegalArgumentException("--features and --cells are used with --format mtx.");
        if (opts.containsKey("reference-groups") == bool(opts, "all-cells-reference", false))
            throw new IllegalArgumentException("Supply either --reference-groups FILE or --all-cells-reference true.");
        for (String key : List.of("hmm", "denoise", "cluster-by-groups", "no-plot", "export-expression"))
            if (opts.containsKey(key)) bool(opts, key, false);
        for (String key : List.of("threads", "window-length", "min-cells-per-gene"))
            if (opts.containsKey(key)) integer(opts, key, 1, 1, Integer.MAX_VALUE);
        if (opts.containsKey("seed")) integer(opts, "seed", 0, 0, Integer.MAX_VALUE);
        if (opts.containsKey("scipen")) integer(opts, "scipen", 0, -9, 9999);
        if (number(opts, "cutoff", 1) < 0) throw new IllegalArgumentException("Supply a nonnegative cutoff.");
        double probability = number(opts, "bayes-max-p-normal", 0.5);
        if (probability < 0 || probability > 1) throw new IllegalArgumentException("Use --bayes-max-p-normal in [0,1].");
        if (!Set.of("i3", "i6").contains(opts.getOrDefault("hmm-type", "i6")))
            throw new IllegalArgumentException("Use i3 or i6 for --hmm-type.");
        if (!Set.of("samples", "subclusters", "cells").contains(opts.getOrDefault("analysis-mode", "samples")))
            throw new IllegalArgumentException("Use samples, subclusters or cells for --analysis-mode.");

        var bridgeOptions = new LinkedHashMap<>(opts);
        bridgeOptions.put("edition", edition);
        bridgeOptions.put("format", format);
        var hashes = new LinkedHashMap<Path,String>();
        var byRole = new LinkedHashMap<String,String>();
        ((Map<?,?>) manifest.get("input_sha256")).forEach((k,v) -> byRole.put(k.toString(), v.toString()));
        var inputs = new ArrayList<>(List.of("counts", "gene-order", "annotations"));
        if (opts.containsKey("reference-groups")) inputs.add("reference-groups");
        if (format.equals("mtx")) inputs.addAll(List.of("features", "cells"));
        for (String key : inputs) {
            Path path = CommotCli.inputFile(opts, key);
            String digest = byRole.containsKey(key) ? byRole.get(key) : hash(path);
            byRole.put(key, digest);
            hashes.put(path, digest);
            bridgeOptions.put(key, path.toString());
        }
        manifest.put("input_sha256", byRole);
        manifest.put("edition", edition);
        String setup = "Install original infercnv " + edition + " with its dependencies and JAGS, then select --rscript and optionally --r-library.";
        if (opts.containsKey("r-library")) {
            Path lib = Path.of(required(opts, "r-library"));
            if (!Files.isDirectory(lib)) return warn(dir, manifest, 3, "R library directory is unavailable. " + setup);
            bridgeOptions.put("r-library", lib.toRealPath().toString());
        }
        Path runtimeRoot = Path.of(System.getProperty("user.home"), ".local", "opt", "omicsmatic", "infercnv");
        String rscript = selectRscript(opts, runtimeRoot, edition);
        Path bridge = work.resolve("infercnv.R");
        try (var in = InferCnvCli.class.getResourceAsStream("infercnv.R")) {
            if (in == null) throw new IOException("Use the executable JAR containing the inferCNV R bridge.");
            Files.copy(in, bridge);
        }
        manifest.put("bridge_sha256", hash(bridge));
        manifest.put("rscript", rscript);
        Path result = Files.createDirectory(work.resolve("results"));
        var command = new ArrayList<>(List.of(rscript, "--vanilla", bridge.toString(), result.toString()));
        bridgeOptions.remove("out");
        bridgeOptions.remove("rscript");
        bridgeOptions.forEach((k,v) -> { command.add(k); command.add(v); });
        Process process;
        try {
            process = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                    .redirectOutput(dir.resolve("infercnv.log").toFile()).start();
        } catch (IOException missing) {
            return warn(dir, manifest, 3, "Could not start " + rscript + ". " + setup);
        }
        int code;
        try {
            code = process.waitFor();
        } catch (InterruptedException interrupted) {
            OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
            process.destroyForcibly();
            process.waitFor();
            throw interrupted;
        }
        manifest.put("runtime_exit_code", code);
        if (code != 0) {
            Path diagnostic = result.resolve("diagnostic.txt");
            String cause = Files.isRegularFile(diagnostic) ? Files.readString(diagnostic).strip() : "R exited " + code + ".";
            return warn(dir, manifest, code == 3 ? 3 : 2, cause + " Inspect infercnv.log. "
                    + (code == 3 ? setup : "Check cell labels, gene identifiers, coordinates, options and available memory."));
        }
        var outputs = new ArrayList<>(List.of("cells.tsv", "genes.tsv", "runtime.json", "upstream/run.final.infercnv_obj"));
        if (bool(opts, "export-expression", false)) outputs.add("expression.tsv.gz");
        for (String name : outputs) {
            Path file = result.resolve(name);
            if (!Files.isRegularFile(file, LinkOption.NOFOLLOW_LINKS) || Files.size(file) == 0)
                throw new IOException("Incomplete inferCNV product " + name + ". Inspect infercnv.log.");
        }
        RegenieRuntime.verify(hashes);
        Path warnings = result.resolve("WARNINGS.md");
        if (Files.exists(warnings)) Files.move(warnings, dir.resolve("WARNINGS.md"));
        promoteLoggedWarnings(dir);
        Files.move(result, dir.resolve("results"));
        manifest.put("analysis_status", Files.exists(dir.resolve("WARNINGS.md")) ? "completed-with-warnings" : "completed");
        return 0;
    }

    static String selectRscript(Map<String,String> opts, Path root, String edition) {
        if (opts.containsKey("rscript")) return executable(required(opts, "rscript"));
        if (edition.equals("1.3.3")) {
            Path historical = root.resolve("1.3.3-r40/bin/Rscript");
            if (Files.isExecutable(historical)) return historical.toString();
        }
        Path pinned = root.resolve(edition).resolve("bin/Rscript");
        return Files.isExecutable(pinned) ? pinned.toString() : "Rscript";
    }

    // A late Bayesian failure can follow successful decoding of original HMM regions.
    static void retainIncomplete(Path upstream, Path directory, Map<String,Object> manifest) throws IOException {
        if (!Files.isDirectory(upstream, LinkOption.NOFOLLOW_LINKS)) return;
        Files.move(upstream, directory.resolve("incomplete-upstream"));
        manifest.put("incomplete_native_output", "incomplete-upstream");
        Files.writeString(directory.resolve("WARNINGS.md"),
                "Original intermediate products are in incomplete-upstream/. Check the error and processing step in infercnv.log. "
                + "Downstream filtering or final estimates may be missing. Use a fresh directory for a full rerun.\n",
                java.nio.file.StandardOpenOption.APPEND);
    }

    // futile.logger writes these messages to stdout without raising R warning conditions.
    static void promoteLoggedWarnings(Path directory) throws IOException {
        var messages = new LinkedHashSet<String>();
        try (var reader = Files.newBufferedReader(directory.resolve("infercnv.log"))) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.startsWith("WARN [") || line.startsWith("ERROR [")) {
                    int end = line.indexOf("] ");
                    messages.add(end < 0 ? line : line.substring(end + 2));
                }
            }
        }
        if (messages.isEmpty()) return;
        Path warnings = directory.resolve("WARNINGS.md");
        String prior = Files.exists(warnings) ? Files.readString(warnings) : "# inferCNV warnings and required actions\n";
        String advice = messages.stream().anyMatch(s -> s.contains("scipen = 100"))
                ? " For the subcluster label-format warning, rerun with --scipen 100." : "";
        Files.writeString(warnings, prior + "\n" + String.join("\n", messages)
                + "\nReview the original messages in infercnv.log." + advice + "\n");
    }

    private static int warn(Path dir, Map<String,Object> manifest, int code, String message) throws IOException {
        manifest.put("analysis_status", code == 3 ? "skipped" : "failed");
        Files.writeString(dir.resolve("WARNINGS.md"), "# inferCNV warnings and required actions\n\n"
                + (code == 3 ? "SKIPPED. " : "ERROR. ") + message + "\nRerun in a new output directory.\n");
        return code;
    }
}
