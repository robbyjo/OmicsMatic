/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

/** Version-selected original Bioconductor GSVA scoring on a prepared bulk expression matrix. */
final class GsvaScoreCli {
    private static final List<String> OUTPUTS =
            List.of("scores.tsv", "coverage.tsv", "unmatched.tsv", "runtime.json");
    private static final String HELP = """
            gsva-score --matrix SAMPLES_BY_GENES.tsv[.gz] --gene-sets SETS.gmt --out NEW_DIR
              [--edition 1.40.1|2.6.15] [--kernel Gaussian|Poisson|none|auto]
              [--min-size N] [--max-size N] [--input-class matrix|summarized-experiment]
              [--storage double|integer] [--rscript Rscript] [--r-library DIR]
            Supply sample_id followed by finite expression values in measured gene columns.
            GMT rows contain a set name, description and gene identifiers. Sets reach the selected original API.
            GSVA 1.40.1 (default) uses gsva(expr, groups) with Gaussian as its default kernel.
            GSVA 2.6.15 uses gsva(gsvaParam(expr, groups)) and defaults to its auto kernel.
            Defaults are min-size 1, unlimited max-size, matrix input and double storage.
            summarized-experiment constructs one named counts assay from the supplied values.
            See results/scores.tsv, coverage.tsv, unmatched.tsv and runtime.json; inspect WARNINGS.md when present.
            """;

    private GsvaScoreCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, Set.of("matrix", "gene-sets", "out", "edition", "kernel", "min-size",
                    "max-size", "input-class", "storage", "rscript", "r-library"));
            int[] exit = {0};
            externalTransaction(opts, "gsva-score", (dir, manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                try {
                    exit[0] = score(opts, dir, work, manifest);
                } catch (IOException | IllegalArgumentException failure) {
                    exit[0] = warn(dir, manifest, 2, failure.getMessage());
                } finally {
                    PredictDbTraining.remove(work);
                }
                if (Files.exists(dir.resolve("WARNINGS.md")))
                    err.print(Files.readString(dir.resolve("WARNINGS.md")));
            });
            if (exit[0] == 0) out.println("GSVA scores written to " + opts.get("out") + "/results/scores.tsv");
            return exit[0];
        } catch (InterruptedException interrupted) {
            Thread.currentThread().interrupt();
            err.println("ERROR. GSVA was interrupted. Rerun in a new output directory.");
            return 2;
        } catch (Exception failure) {
            err.println("ERROR. " + failure.getMessage());
            return 2;
        }
    }

    private static int score(Map<String,String> opts, Path dir, Path work, Map<String,Object> manifest)
            throws IOException, InterruptedException {
        String edition = opts.getOrDefault("edition", "1.40.1");
        if (!Set.of("1.40.1", "2.6.15").contains(edition))
            throw new IllegalArgumentException("Choose GSVA edition 1.40.1 or 2.6.15.");
        boolean legacy = edition.equals("1.40.1");
        String kernel = opts.getOrDefault("kernel", legacy ? "Gaussian" : "auto");
        if (!Set.of("Poisson", "Gaussian", "none", "auto").contains(kernel) || legacy && kernel.equals("auto"))
            throw new IllegalArgumentException("Use Gaussian, Poisson or none. Only edition 2.6.15 supports auto.");
        String type = opts.getOrDefault("input-class", "matrix");
        String storage = opts.getOrDefault("storage", "double");
        if (!Set.of("matrix", "summarized-experiment").contains(type))
            throw new IllegalArgumentException("Use matrix or summarized-experiment for --input-class.");
        if (!Set.of("integer", "double").contains(storage))
            throw new IllegalArgumentException("Use integer or double for --storage.");
        int min = integer(opts, "min-size", 1, 1, Integer.MAX_VALUE);
        String max = opts.containsKey("max-size")
                ? Integer.toString(integer(opts, "max-size", 1, min, Integer.MAX_VALUE)) : "Inf";
        Path matrix = CommotCli.inputFile(opts, "matrix");
        Path gmt = CommotCli.inputFile(opts, "gene-sets");
        var before = (Map<?,?>) manifest.get("input_sha256");
        Path known = Path.of(System.getProperty("user.home"), ".local", "opt", "omicsmatic", "gsva", edition, "bin", "Rscript");
        String rscript = executable(opts.getOrDefault("rscript", Files.isRegularFile(known) ? known.toString() : "Rscript"));
        String library = opts.getOrDefault("r-library", "");
        String setup = "Select Rscript and an R library containing original GSVA " + edition
                + ", SummarizedExperiment, BiocParallel and jsonlite using --rscript and --r-library.";
        if (opts.containsKey("r-library")) {
            Path candidate = Path.of(required(opts, "r-library"));
            if (!Files.isDirectory(candidate))
                return warn(dir, manifest, 3, "R library directory is unavailable. " + setup);
            library = candidate.toRealPath().toString();
        }
        Path bridge = work.resolve("gsva_score.R");
        try (var stream = GsvaScoreCli.class.getResourceAsStream("gsva_score.R")) {
            if (stream == null) throw new IOException("The GSVA bridge is missing. Use the complete executable JAR.");
            Files.copy(stream, bridge);
        }
        Path result = Files.createDirectory(work.resolve("results"));
        List<String> command = List.of(rscript, "--vanilla", bridge.toString(), matrix.toString(), gmt.toString(),
                result.toString(), edition, kernel, type, Integer.toString(min), max, storage, library);
        manifest.put("edition", edition);
        manifest.put("kernel", kernel);
        manifest.put("input_class", type);
        manifest.put("rscript", rscript);
        manifest.put("r_library", library);
        manifest.put("bridge_sha256", hash(bridge));
        Process process;
        try {
            process = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                    .redirectOutput(dir.resolve("gsva.log").toFile()).start();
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
            return warn(dir, manifest, code == 3 ? 3 : 2, cause + " Inspect gsva.log. "
                    + (code == 3 ? setup : "Check the measured gene identifiers, finite input, size limits and original R diagnostic."));
        }
        for (String name : OUTPUTS) {
            Path p = result.resolve(name);
            if (!Files.isRegularFile(p, LinkOption.NOFOLLOW_LINKS) || Files.size(p) == 0)
                throw new IOException("Incomplete GSVA product " + name + ". Inspect gsva.log.");
        }
        RegenieRuntime.verify(Map.of(matrix, before.get("matrix").toString(), gmt, before.get("gene-sets").toString()));
        Path notes = result.resolve("warnings.txt");
        List<String> messages = new ArrayList<>();
        if (Files.exists(notes)) {
            messages.addAll(Files.readAllLines(notes));
            Files.delete(notes);
        }
        messages.addAll(upstreamAlerts(dir.resolve("gsva.log"), manifest));
        if (!messages.isEmpty()) {
            Files.writeString(dir.resolve("WARNINGS.md"), "# GSVA warnings and required actions\n\n"
                    + String.join("\n", messages) + "\n\nReview these upstream and coverage diagnostics before interpreting scores.\n");
        }
        Files.move(result, dir.resolve("results"));
        manifest.put("analysis_status", Files.exists(dir.resolve("WARNINGS.md")) ? "completed-with-warnings" : "completed");
        return 0;
    }

    // The modern package prints cli_alert_warning messages without raising ordinary R warnings.
    static List<String> upstreamAlerts(Path log, Map<String,Object> manifest) throws IOException {
        Set<String> alerts = new LinkedHashSet<>();
        try (var reader = new BufferedReader(new InputStreamReader(Files.newInputStream(log), StandardCharsets.UTF_8))) {
            reader.lines().forEach(line -> {
                String text = line.strip();
                if (text.startsWith("! ")) alerts.add(text.substring(2));
                int start = text.indexOf("Row-wise ECDF estimation");
                if (start >= 0) manifest.put("upstream_ecdf_message", text.substring(start));
                if (text.contains("Direct row-wise ECDFs estimation"))
                    manifest.put("upstream_ecdf_message", "Direct row-wise ECDFs estimation");
            });
        }
        return List.copyOf(alerts);
    }

    private static int warn(Path dir, Map<String,Object> manifest, int code, String cause) throws IOException {
        manifest.put("analysis_status", code == 3 ? "skipped" : "failed");
        Files.writeString(dir.resolve("WARNINGS.md"), "# GSVA warnings and required actions\n\n"
                + (code == 3 ? "SKIPPED. " : "ERROR. ") + cause + "\nRerun in a new output directory.\n");
        return code;
    }
}
