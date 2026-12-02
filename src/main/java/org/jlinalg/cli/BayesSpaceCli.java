/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class BayesSpaceCli {
    private static final Set<String> KEYS = Set.of("profile", "input", "out", "library", "rscript", "markers", "marker-panel",
            "sample-field", "image-field", "clusters", "seed", "iterations", "burn-in", "save-chain", "timeout");
    private static final String INSTALL = "Install BayesSpace 1.5.1 in a compatible R library. Joint profiles also require harmony. "
            + "See docs/bayesspace.md for installation. Supply --rscript and --library, or skip this analysis.";
    private BayesSpaceCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    bayesspace --profile PROFILE --input FILE --out NEW_DIR
                    module-means   Java aggregation of module PC1 by sample and published cluster.
                                   Input TSV columns: module, barcode, sample, cluster, PC1.
                    joint-human    Study's human coordinate offsets, 50 PCs, Harmony and q=5..10.
                    joint-mouse    Mouse coordinate offsets, 50 PCs, Harmony and archived q=15,10,20.
                    subspot-script Temporal cortex scripts: 7 PCs, q=8, 10000 draws, burn-in 1000.
                    subspot-paper  Paper's 100000 draws and 10000 burn-in with other script settings.
                    R profiles take a SingleCellExperiment RDS with counts and Visium coordinates.
                    Subspot profiles also accept a classic Space Ranger output directory.
                    Options: --rscript PATH --library DIR --iterations N --burn-in N --seed N
                             --save-chain true|false --timeout SECONDS
                    Joint only: --sample-field FIELD --image-field FIELD --clusters 9,10
                    Subspot only: --marker-panel 28|29 or --markers FILE (one exact feature name per line)
                    """);
            return 0;
        }
        try {
            var options = options(args, KEYS);
            int[] exit = {0};
            externalTransaction(options, "bayesspace", (dir, manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                Path candidate = Files.createDirectory(work.resolve("candidate"));
                String note;
                try {
                    var cfg = settings(options);
                    manifest.put("settings", cfg);
                    Path input = Path.of(cfg.get("input"));
                    if (Files.isRegularFile(input)) manifest.put("input_sha256", hash(input));
                    if (cfg.containsKey("markers")) manifest.put("markers_sha256", hash(Path.of(cfg.get("markers"))));
                    if (cfg.get("profile").equals("module-means")) {
                        note = SpatialModuleMeans.run(input, candidate);
                    } else {
                        exit[0] = upstream(options, cfg, work, dir.resolve("runtime.log"));
                        note = Files.readString(work.resolve("notice.txt"));
                    }
                    if (exit[0] == 0) Files.move(candidate, dir.resolve("results"));
                } catch (Exception failure) {
                    exit[0] = 2;
                    note = failure.getMessage() + "\nCheck the input and settings, inspect runtime.log when present, and rerun in a new directory.";
                } finally {
                    try (var files = Files.walk(work)) {
                        for (Path p : files.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                }
                String state = switch (exit[0]) {
                    case 0 -> "completed";
                    case 3 -> "skipped-dependency-unavailable";
                    default -> "failed";
                };
                manifest.put("analysis_status", state);
                Files.writeString(dir.resolve("analysis-status.json"), FastpJson.json(Map.of("status", state, "exit", exit[0])));
                Files.writeString(dir.resolve("WARNINGS.md"), "# BayesSpace " + state + "\n\n" + note + "\n");
            });
            Path dest = Path.of(required(options, "out")).toAbsolutePath();
            err.println("BAYESSPACE " + (exit[0] == 3 ? "SKIPPED. " : exit[0] == 2 ? "FAILED. " : "") + "Read " + dest.resolve("WARNINGS.md"));
            if (exit[0] == 0) out.println("Results in " + dest.resolve("results"));
            return exit[0];
        } catch (Exception failure) {
            err.println("BAYESSPACE FAILED. " + failure.getMessage());
            return 2;
        }
    }

    private static Map<String,String> settings(Map<String,String> o) throws IOException {
        String profile = required(o, "profile");
        if (!Set.of("module-means", "joint-human", "joint-mouse", "subspot-script", "subspot-paper").contains(profile))
            throw new IllegalArgumentException("Unknown BayesSpace profile: " + profile);
        var cfg = new LinkedHashMap<String,String>();
        cfg.put("profile", profile);
        cfg.put("input", Path.of(required(o, "input")).toRealPath().toString());
        var allowed = new HashSet<>(Set.of("profile", "input", "out"));
        if (!profile.equals("module-means")) {
            allowed.addAll(Set.of("iterations", "burn-in", "seed", "save-chain", "rscript", "library", "timeout"));
            boolean joint = profile.startsWith("joint-");
            allowed.addAll(joint ? Set.of("sample-field", "image-field", "clusters") : Set.of("markers", "marker-panel"));
            int draws = integer(o, "iterations", joint ? 5000 : profile.equals("subspot-script") ? 10000 : 100000, 100, Integer.MAX_VALUE);
            cfg.put("iterations", Integer.toString(draws));
            if (o.containsKey("burn-in")) cfg.put("burn-in", Integer.toString(integer(o, "burn-in", 0, 0, draws-1)));
            cfg.put("seed", Integer.toString(integer(o, "seed", 149, 0, Integer.MAX_VALUE)));
            cfg.put("save-chain", Boolean.toString(bool(o, "save-chain", !joint)));
            if (o.containsKey("library")) cfg.put("library", Path.of(required(o, "library")).toAbsolutePath().toString());
            for (String key : List.of("sample-field", "image-field", "clusters"))
                if (o.containsKey(key)) cfg.put(key, required(o, key));
            if (o.containsKey("marker-panel")) {
                String panel = required(o, "marker-panel");
                if (!Set.of("28", "29").contains(panel) || o.containsKey("markers"))
                    throw new IllegalArgumentException("Select one marker panel (28 or 29) or a marker file");
                cfg.put("marker-panel", panel);
            }
            if (o.containsKey("markers")) cfg.put("markers", Path.of(required(o, "markers")).toRealPath().toString());
        }
        if (!allowed.containsAll(o.keySet())) throw new IllegalArgumentException("Inapplicable option for " + profile);
        return cfg;
    }

    private static int upstream(Map<String,String> o, Map<String,String> cfg, Path work, Path log) throws Exception {
        int timeout = integer(o, "timeout", 86400, 1, 604800);
        try (var in = BayesSpaceCli.class.getResourceAsStream("/org/jlinalg/omics/bayesspace.R")) {
            if (in == null) throw new IOException("Packaged R driver missing");
            Files.copy(in, work.resolve("bayesspace.R"));
        }
        var cmd = new ArrayList<>(List.of(executable(o.getOrDefault("rscript", "Rscript")), "--vanilla", "bayesspace.R"));
        cfg.forEach((key, value) -> { cmd.add(key); cmd.add(value); });
        var builder = new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        for (String threads : List.of("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"))
            builder.environment().put(threads, "1");
        Process process;
        try { process = builder.start(); }
        catch (IOException unavailable) {
            Files.writeString(work.resolve("notice.txt"), "Rscript could not start. " + unavailable.getMessage() + "\n" + INSTALL);
            return 3;
        }
        try {
            if (!process.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("BayesSpace exceeded " + timeout + " seconds");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
                process.waitFor();
            }
        }
        if (process.exitValue() == 3 && Files.isRegularFile(work.resolve("notice.txt"))) {
            Files.writeString(work.resolve("notice.txt"), "\n" + INSTALL, StandardOpenOption.APPEND);
            return 3;
        }
        if (process.exitValue() != 0) throw new IOException(Files.exists(work.resolve("notice.txt"))
                ? Files.readString(work.resolve("notice.txt")) : "R analysis exited " + process.exitValue() + ". Inspect runtime.log.");
        return 0;
    }
}
