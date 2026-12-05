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
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.*;

/** Original Tangram mapping, annotation transfer and expression projection. */
final class TangramCli {
    private static final String SETUP = "Install tangram-sc 1.0.3 with compatible PyTorch, Scanpy and AnnData, then select --python PATH.";
    private static final Set<String> OPTIONS = Set.of("reference", "spatial", "markers", "rank-markers",
            "prepared", "mode", "annotation", "project-genes", "density-prior", "scale", "learning-rate",
            "lambda-d", "device", "epochs", "seed", "threads", "python", "out");
    private static final String HELP = """
            tangram --reference REF.h5ad --spatial SPATIAL.h5ad --out NEW_DIR
              [--mode cells|clusters] [--annotation OBS_COLUMN] [--project-genes true|false]
              [--markers GENES.txt | --rank-markers N | --prepared true]
              [--density-prior rna_count_based|uniform|none] [--scale true|false]
              [--learning-rate 0.1] [--lambda-d 0] [--epochs 1000] [--seed N]
              [--device cpu|cuda:N] [--threads 1] [--python PATH]
            Maps expression from AnnData X using original tangram-sc 1.0.3. Clusters require an
            annotation column. Ranking uses the top N genes per annotation from Scanpy on X.
            With no supplied markers, pp_adatas uses all overlapping genes. Prepared mode uses
            the stored Tangram training genes, overlap genes and density priors from both inputs.
            A supplied positive seed fixes optimizer initialization and Python's gene-set hash ordering.
            Results include mapping.h5ad, runtime.json, annotation scores when an annotation is
            selected and gene-expression.h5ad when --project-genes true is selected.
            Warnings and corrective actions are written to WARNINGS.md. Missing runtime exits 3.
            tangram project-cell-annotations --mapping MAP.h5ad --spatial SPATIAL.h5ad --annotation OBS_COLUMN --out NEW_DIR
            """;

    private TangramCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("project-cell-annotations"))
            return TangramProjectionCommand.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, OPTIONS);
            int[] status = {0};
            externalTransaction(opts, "tangram", (dir, manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                try {
                    status[0] = map(opts, dir, work, manifest);
                } catch (IOException | IllegalArgumentException exc) {
                    status[0] = warn(dir, manifest, 2, exc.getMessage());
                } finally {
                    PredictDbTraining.remove(work);
                }
                if (Files.exists(dir.resolve("WARNINGS.md"))) err.print(Files.readString(dir.resolve("WARNINGS.md")));
            });
            if (status[0] == 0) out.println("Tangram results written to " + opts.get("out") + "/results");
            return status[0];
        } catch (InterruptedException exc) {
            Thread.currentThread().interrupt();
            err.println("ERROR. Tangram was interrupted. Rerun in a new output directory.");
        } catch (Exception exc) {
            err.println("ERROR. " + exc.getMessage());
        }
        return 2;
    }

    private static int map(Map<String,String> opts, Path dir, Path work, Map<String,Object> manifest)
            throws IOException, InterruptedException {
        int threads = integer(opts, "threads", 1, 1, Integer.MAX_VALUE);
        integer(opts, "epochs", 1000, 1, Integer.MAX_VALUE);
        if (opts.containsKey("seed")) integer(opts, "seed", 0, 0, Integer.MAX_VALUE);
        if (opts.containsKey("rank-markers")) integer(opts, "rank-markers", 0, 1, Integer.MAX_VALUE);
        if (number(opts, "learning-rate", 0.1) <= 0 || number(opts, "lambda-d", 0) < 0)
            throw new IOException("Use a positive learning rate and nonnegative density weight.");
        boolean prepared = bool(opts, "prepared", false);
        boolean genes = bool(opts, "project-genes", false);
        bool(opts, "scale", true);
        if (((prepared || opts.containsKey("rank-markers")) && opts.containsKey("markers"))
                || (prepared && opts.containsKey("rank-markers")))
            throw new IOException("Choose at most one of --prepared true, --markers and --rank-markers.");
        if (opts.getOrDefault("mode", "cells").equals("clusters") || opts.containsKey("rank-markers"))
            required(opts, "annotation");
        var bridgeOptions = new LinkedHashMap<>(opts);
        bridgeOptions.remove("python");
        var inputs = new LinkedHashMap<Path,String>();
        var roles = new LinkedHashMap<String,String>();
        for (String key : List.of("reference", "spatial", "markers")) {
            if (key.equals("markers") && !opts.containsKey(key)) continue;
            Path file = CommotCli.inputFile(opts, key);
            String sha = hash(file);
            inputs.put(file, sha);
            roles.put(key, sha);
            bridgeOptions.put(key, file.toString());
        }
        manifest.put("input_sha256", roles);
        Path known = Path.of(System.getProperty("user.home"), ".local", "opt", "omicsmatic", "tangram",
                "1.0.3", "bin", "python");
        String python = executable(opts.getOrDefault("python", Files.isExecutable(known) ? known.toString() : "python3"));
        manifest.put("python", python);
        Path bridge = work.resolve("tangram_map.py");
        try (var in = TangramCli.class.getResourceAsStream("tangram_map.py")) {
            if (in == null) throw new IOException("The Tangram bridge is missing. Use the complete OmicsMatic JAR.");
            Files.copy(in, bridge);
        }
        manifest.put("bridge_sha256", hash(bridge));
        var results = Files.createDirectory(work.resolve("results"));
        bridgeOptions.put("out", results.toString());
        var cmd = new ArrayList<>(List.of(python, "-B", bridge.toString()));
        bridgeOptions.forEach((key, value) -> { cmd.add("--" + key); cmd.add(value); });
        Path log = dir.resolve("tangram.log");
        var builder = new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        for (String env : List.of("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"))
            builder.environment().put(env, Integer.toString(threads));
        if (opts.containsKey("seed")) builder.environment().put("PYTHONHASHSEED", opts.get("seed"));
        Process child;
        try {
            child = builder.start();
        } catch (IOException exc) {
            return warn(dir, manifest, 3, "Could not start " + python + ". " + SETUP);
        }
        int status;
        try {
            status = child.waitFor();
        } catch (InterruptedException exc) {
            OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
            child.destroyForcibly();
            child.waitFor();
            throw exc;
        }
        manifest.put("runtime_exit_code", status);
        if (status != 0) {
            String detail;
            try (var lines = Files.lines(log)) {
                detail = lines.filter(line -> !line.isBlank()).reduce((a,b) -> b).orElse("Python exited " + status + ".");
            }
            return warn(dir, manifest, status == 3 ? 3 : 2, detail + " Inspect tangram.log. "
                    + (status == 3 ? SETUP : "Check the supplied matrices, training genes and selected labels."));
        }
        var products = new ArrayList<>(List.of("mapping.h5ad", "runtime.json"));
        if (opts.containsKey("annotation")) products.add("cell-type-scores.tsv");
        if (genes) products.add("gene-expression.h5ad");
        for (String name : products) {
            Path product = results.resolve(name);
            if (!Files.isRegularFile(product, LinkOption.NOFOLLOW_LINKS) || Files.size(product) == 0)
                throw new IOException("Missing or empty Tangram product " + name + ". Inspect tangram.log.");
        }
        RegenieRuntime.verify(inputs);
        Path warnings = results.resolve("WARNINGS.md");
        if (Files.exists(warnings)) Files.move(warnings, dir.resolve("WARNINGS.md"));
        Files.move(results, dir.resolve("results"));
        manifest.put("analysis_status", Files.exists(dir.resolve("WARNINGS.md")) ? "completed-with-warnings" : "completed");
        return 0;
    }

    private static int warn(Path dir, Map<String,Object> manifest, int code, String detail) throws IOException {
        manifest.put("analysis_status", code == 3 ? "skipped" : "failed");
        Files.writeString(dir.resolve("WARNINGS.md"), "# Tangram warnings and required actions\n\n"
                + (code == 3 ? "SKIPPED. " : "ERROR. ") + detail + "\nRerun in a new output directory.\n");
        return code;
    }
}
