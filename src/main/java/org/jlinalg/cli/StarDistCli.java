/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class StarDistCli {
    private static final Set<String> PROFILES = Set.of("lung-he", "lung-gex", "adrenal-he", "volume", "train-volume");
    private static final Set<String> OPTIONS = Set.of("profile", "image", "models", "model-dir", "pairs", "training-config",
            "probability", "nms", "block-size", "overlap", "context", "python", "timeout", "out");
    private static final String INSTALL = "Install the private CPU runtime and named weights using tools/literature/stardist/install.py. "
            + "Supply --python and, if needed, --models or --model-dir. Skip segmentation where installation is unavailable.";
    private StarDistCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    stardist --profile PROFILE --python PYTHON --out NEW_DIRECTORY
                    lung-he      Prepared H&E at 0.38 microns/pixel, bin2cell 0.3.2, probability/NMS 0.1/0.1.
                    lung-gex     Smoothed expression image at 0.38 microns/pixel, same thresholds, fluorescence model.
                    adrenal-he   Prepared H&E at 0.5 microns/pixel, bin2cell 0.3.0, probability 0.01 and model NMS.
                    volume       Segment a ZYX TIFF with supplied 3D model or the explicitly selected demo weights.
                    train-volume Train a 3D model on distinct training and validation image/label pairs.
                    For 2D use --image FILE [--models DIRECTORY] [--block-size N --overlap N --context N].
                    For volume use --image TIFF and one of --model-dir DIRECTORY or --models DIRECTORY (3D_demo).
                    Inference accepts --probability P and --nms P overrides. Training uses --pairs TSV --training-config JSON.
                    See docs/stardist.md for image preparation, dependencies and example inputs.
                    """);
            return 0;
        }
        try {
            var options = options(args, OPTIONS);
            int[] status = {0};
            externalTransaction(options, "stardist", (dir, manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                try {
                    var config = settings(options);
                    manifest.put("settings", config);
                    for (String file : List.of("image", "pairs", "config")) {
                        if (config.containsKey(file)) manifest.put(file + "_sha256", hash(Path.of(config.get(file))));
                    }
                    status[0] = execute(options, config, work, dir.resolve("runtime.log"));
                    if (status[0] == 0) Files.move(work.resolve("candidate"), dir.resolve("results"));
                } catch (Exception failure) {
                    status[0] = 2;
                    Files.writeString(work.resolve("notice.txt"), Objects.toString(failure.getMessage(), failure.toString()));
                } finally {
                    String state = switch (status[0]) { case 0 -> "completed"; case 3 -> "skipped-dependency-unavailable"; default -> "failed"; };
                    String message = Files.exists(work.resolve("notice.txt")) ? Files.readString(work.resolve("notice.txt")) : "";
                    if (status[0] == 3) message += "\n\n" + INSTALL;
                    if (status[0] == 2) message += "\n\nInspect runtime.log and verify image dimensions, thresholds, input files and model configuration. Rerun in a new directory.";
                    manifest.put("analysis_status", state);
                    Files.writeString(dir.resolve("WARNINGS.md"), "# StarDist " + state + "\n\n" + message + "\n");
                    Files.writeString(dir.resolve("analysis-status.json"), FastpJson.json(Map.of("status", state, "exit", status[0])));
                    try (var entries = Files.walk(work)) {
                        for (Path p : entries.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                }
            });
            Path dest = Path.of(required(options, "out")).toAbsolutePath();
            err.println("STARDIST " + (status[0] == 3 ? "SKIPPED. " : status[0] == 2 ? "FAILED. " : "") + "Read " + dest.resolve("WARNINGS.md"));
            if (status[0] == 0) out.println("Results in " + dest.resolve("results"));
            return status[0];
        } catch (Exception failure) {
            err.println("STARDIST FAILED. " + failure.getMessage());
            return 2;
        }
    }

    private static Map<String,String> settings(Map<String,String> options) throws IOException {
        String profile = required(options, "profile");
        if (!PROFILES.contains(profile)) throw new IllegalArgumentException("Unknown StarDist profile: " + profile);
        var allowed = new HashSet<>(Set.of("profile", "out", "python", "timeout"));
        var cfg = new LinkedHashMap<String,String>();
        cfg.put("profile", profile);
        var files = profile.equals("train-volume") ? List.of("pairs", "config") : List.of("image");
        for (String key : files) {
            String option = key.equals("config") ? "training-config" : key;
            allowed.add(option);
            Path path = Path.of(required(options, option)).toRealPath();
            if (!Files.isRegularFile(path)) throw new IOException("Expected file for --" + option);
            cfg.put(key, path.toString());
        }
        if (!profile.equals("train-volume")) {
            allowed.addAll(Set.of("models", "probability", "nms"));
            for (String key : List.of("probability", "nms")) {
                if (!options.containsKey(key)) continue;
                double value = number(options, key, 0);
                if (value < 0 || value > 1) throw new IllegalArgumentException("--" + key + " must be within [0,1]");
                cfg.put(key, Double.toString(value));
            }
            if (profile.equals("volume")) {
                allowed.add("model-dir");
                if (options.containsKey("models") == options.containsKey("model-dir"))
                    throw new IllegalArgumentException("Select a custom --model-dir or explicitly select the demo using --models");
            } else {
                allowed.addAll(Set.of("block-size", "overlap", "context"));
                for (String key : List.of("block-size", "overlap", "context")) {
                    if (options.containsKey(key)) cfg.put(key, Integer.toString(integer(options, key, 0, key.equals("block-size") ? 1 : 0, Integer.MAX_VALUE)));
                }
            }
            for (String key : List.of("models", "model-dir")) {
                if (options.containsKey(key)) cfg.put(key, Path.of(required(options, key)).toAbsolutePath().normalize().toString());
            }
        }
        if (!allowed.containsAll(options.keySet())) throw new IllegalArgumentException("Inapplicable option for " + profile);
        return cfg;
    }

    private static int execute(Map<String,String> options, Map<String,String> cfg, Path work, Path log) throws Exception {
        int timeout = integer(options, "timeout", 86400, 1, 604800);
        try (var in = StarDistCli.class.getResourceAsStream("/org/jlinalg/omics/stardist_driver.py")) {
            if (in == null) throw new IOException("Packaged StarDist driver missing");
            Files.copy(in, work.resolve("driver.py"));
        }
        var cmd = new ArrayList<>(List.of(executable(options.getOrDefault("python", "python3")), "-I", "-B", "driver.py"));
        cfg.forEach((k,v) -> { cmd.add("--" + k); cmd.add(v); });
        var builder = new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        for (String key : List.of("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","TF_NUM_INTRAOP_THREADS","TF_NUM_INTEROP_THREADS"))
            builder.environment().put(key, "1");
        builder.environment().put("CUDA_VISIBLE_DEVICES", "-1");
        builder.environment().put("KERAS_HOME", work.resolve("keras").toString());
        builder.environment().put("MPLCONFIGDIR", work.resolve("mpl").toString());
        builder.environment().put("NUMBA_CACHE_DIR", work.resolve("numba").toString());
        Process process;
        try { process = builder.start(); }
        catch (IOException missing) {
            Files.writeString(work.resolve("notice.txt"), "Python could not start. " + missing.getMessage());
            return 3;
        }
        try {
            if (!process.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("StarDist exceeded " + timeout + " seconds");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
                process.waitFor();
            }
        }
        return switch (process.exitValue()) { case 0 -> 0; case 3 -> 3; default -> 2; };
    }
}
