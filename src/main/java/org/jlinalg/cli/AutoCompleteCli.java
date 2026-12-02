/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class AutoCompleteCli {
    private static final Set<String> COMMON = Set.of("input", "id-column", "out", "model");
    private static final Set<String> FIT = Set.of("runtime", "target", "epochs", "seed", "imputations", "batch-size",
            "learning-rate", "momentum", "depth", "encoding-ratio", "copy-mask", "threads", "train-fraction", "bootstrap", "timeout");
    private static final String INSTALL = "Use Python 3.11+ to run tools/literature/install_autocomplete.py --allow-install --environment NEW_DIR --report REPORT_DIR on Windows x64, then supply --runtime NEW_DIR. If installation is unavailable, skip fitting.";
    private static final String SCALE = "The archived release rescales binary sigmoid scores with the training standard deviation and mean. Values may lie outside [0,1]. Use the reported scale when interpreting or analyzing imputations.\n";
    private AutoCompleteCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    autocomplete --input TRAIN.csv --id-column ID --runtime DIR --out NEW_DIR
                      [--target TARGET.csv] [--epochs 200] [--copy-mask 0.3] [--learning-rate 0.1]
                      [--batch-size 2048] [--seed 0] [--imputations 1] [--bootstrap true|false]
                      [--threads 1] [--momentum 0.9] [--depth 1] [--encoding-ratio 1] [--train-fraction 0.8] [--timeout 86400]
                    autocomplete --model MODEL.omac --input TARGET.csv --id-column ID --out NEW_DIR
                    Empty CSV trait cells denote missing values. Multiple draws bootstrap the training participants.
                    Each draw has its own imputed.csv, model.omac and training-loss.json. Java can apply a saved numeric model.
                    """);
            return 0;
        }
        try {
            var keys = new HashSet<>(COMMON);
            keys.addAll(FIT);
            var opts = options(args, keys);
            int[] exit = {0};
            externalTransaction(opts, "autocomplete", (dir, manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                String message;
                try {
                    var input = Path.of(required(opts, "input")).toAbsolutePath().normalize();
                    String id = required(opts, "id-column");
                    if (!Files.isRegularFile(input)) throw new IOException("Input file is unavailable: " + input);
                    if (opts.containsKey("model")) {
                        if (!COMMON.containsAll(opts.keySet())) throw new IOException("Training options cannot be used with --model");
                        Path model = Path.of(opts.get("model"));
                        manifest.put("model_sha256", hash(model));
                        manifest.put("inference", new AutoCompleteModel(model).apply(input, id, work.resolve("imputed.csv")));
                        Files.move(work.resolve("imputed.csv"), dir.resolve("imputed.csv"));
                    } else {
                        exit[0] = fit(opts, work, dir, manifest);
                    }
                    message = exit[0] == 3 ? manifest.get("dependency_issue") + "\n\n" + INSTALL : SCALE;
                } catch (Exception failure) {
                    exit[0] = 2;
                    message = failure.getMessage() + "\nCheck the input CSV, trait variance, options, and external.log if present. Rerun in a new output directory.";
                } finally {
                    try (var entries = Files.walk(work)) {
                        for (Path p : entries.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                }
                String status = switch (exit[0]) { case 0 -> "completed"; case 3 -> "skipped-dependency-unavailable"; default -> "failed"; };
                manifest.put("analysis_status", status);
                Files.writeString(dir.resolve("analysis-status.json"), FastpJson.json(Map.of("status", status, "exit", exit[0])));
                Files.writeString(dir.resolve("WARNINGS.md"), "# AUTOCOMPLETE " + status.toUpperCase(Locale.ROOT) + "\n\n" + message + "\n");
            });
            Path dest = Path.of(opts.get("out")).toAbsolutePath();
            err.println("AUTOCOMPLETE: read " + dest.resolve("WARNINGS.md"));
            if (exit[0] == 0) out.println("AutoComplete results: " + dest);
            return exit[0];
        } catch (Exception failure) {
            err.println("AUTOCOMPLETE FAILED: " + failure.getMessage());
            return 2;
        }
    }

    private static int fit(Map<String,String> o, Path work, Path dir, Map<String,Object> manifest) throws Exception {
        if (!o.containsKey("runtime")) {
            manifest.put("dependency_issue", "Training requires --runtime.");
            return 3;
        }
        Path runtime = Path.of(required(o,"runtime")).toAbsolutePath().normalize();
        Path python = runtime.resolve("tools/python.exe");
        if (!Files.isRegularFile(python) || !Files.isRegularFile(runtime.resolve(".omicsmatic-autocomplete.json"))) {
            manifest.put("dependency_issue", "The selected directory lacks the managed AutoComplete interpreter or installation receipt: " + runtime);
            return 3;
        }
        var cfg = new TreeMap<>(o);
        cfg.put("runtime", runtime.toString());
        for (String k : List.of("input","target")) {
            if (o.containsKey(k)) {
                var file = Path.of(required(o,k)).toAbsolutePath().normalize();
                cfg.put(k, file.toString());
                manifest.put(k + "_file_sha256", hash(file));
            }
        }
        int draws = integer(o, "imputations", 1, 1, 1000);
        cfg.put("imputations", Integer.toString(draws));
        boolean bootstrap = bool(o, "bootstrap", draws > 1);
        if (draws > 1 && !bootstrap) throw new IOException("Multiple imputations require bootstrap training");
        cfg.put("bootstrap", Boolean.toString(bootstrap));
        cfg.put("seed", Integer.toString(integer(o, "seed", 0, 0, Integer.MAX_VALUE - draws + 1)));
        cfg.put("epochs", Integer.toString(integer(o, "epochs", 200, 1, 100000)));
        cfg.put("depth", Integer.toString(integer(o, "depth", 1, 1, 128)));
        cfg.put("batch-size", Integer.toString(integer(o, "batch-size", 2048, 1, 1000000)));
        cfg.put("threads", Integer.toString(integer(o, "threads", 1, 1, 256)));
        for (var entry : Map.of("momentum", 0.9, "learning-rate", 0.1, "copy-mask", 0.3,
                "encoding-ratio", 1.0, "train-fraction", 0.8).entrySet()) {
            String key = entry.getKey();
            double value = number(o, key, entry.getValue());
            boolean valid = switch (key) {
                case "copy-mask" -> value >= 0 && value <= 1;
                case "momentum" -> value >= 0;
                case "train-fraction" -> value > 0 && value < 1;
                default -> value > 0;
            };
            if (!valid) throw new IOException("Invalid --" + key);
            cfg.put(key, Double.toString(value));
        }
        int timeout = integer(o, "timeout", 86400, 1, 604800);
        Files.writeString(work.resolve("request.json"), FastpJson.json(cfg));
        try (var resource = AutoCompleteCli.class.getResourceAsStream("autocomplete_driver.py")) {
            if (resource == null) throw new IOException("Missing packaged AutoComplete driver");
            Files.copy(resource, work.resolve("driver.py"));
        }
        manifest.put("release", "AutoComplete 1.0.0, Zenodo 8243106");
        manifest.put("fit_settings", cfg);
        Process job;
        try {
            job = new ProcessBuilder(python.toString(), "-I", "-B", "-u", "driver.py", "request.json")
                    .directory(work.toFile()).redirectErrorStream(true).redirectOutput(dir.resolve("external.log").toFile()).start();
        } catch (IOException unavailable) {
            manifest.put("dependency_issue", "Could not start the private Python interpreter: " + unavailable.getMessage());
            return 3;
        }
        try {
            if (!job.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("Training timed out after " + timeout + " seconds");
        } finally {
            if (job.isAlive()) { job.destroyForcibly(); job.waitFor(); }
        }
        if (job.exitValue() == 3) {
            manifest.put("dependency_issue", Files.readString(dir.resolve("external.log")).strip());
            return 3;
        }
        if (job.exitValue() != 0) throw new IOException("Archived fit or result validation failed. See the final exception in external.log.");
        Files.move(work.resolve("results"), dir.resolve("results"));
        return 0;
    }
}
