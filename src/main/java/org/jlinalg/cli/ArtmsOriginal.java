/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Runs the released file-mode quantification pipeline inside a private staging directory. */
final class ArtmsOriginal {
    static final Set<String> OPTIONS = Set.of("out", "evidence", "keys", "contrasts", "settings",
            "rscript", "r-library", "timeout-seconds");
    private static final List<String> PRODUCTS = List.of(
            "comparisons.txt", "comparisons_ModelQC.txt", "comparisons_sampleSize.txt",
            "comparisons_experimentPower.txt", "comparisons-mss-sampleQuant.txt",
            "comparisons-mss-groupQuant.txt", "comparisons-mss-FeatureLevelData.txt",
            "comparisons-mss-ProteinLevelData.txt", "msstats-input.tsv", "fit.rds", "settings.yaml");

    private ArtmsOriginal() {}

    static void run(Map<String, String> options, Path directory, Map<String, Object> manifest,
                    List<String> warnings) throws Exception {
        Path scratch = Files.createDirectory(directory.resolve("runtime"));
        Path log = directory.getParent().resolve("original.log");
        try {
            Map<String, String> inputHashes = new LinkedHashMap<>();
            for (String key : List.of("evidence", "keys", "contrasts", "settings")) {
                if (key.equals("settings") && !options.containsKey(key)) continue;
                String value = options.get(key);
                if (value == null || value.isBlank() || !Files.isRegularFile(Path.of(value)))
                    throw new NoSuchFileException("Supply a readable --" + key + " file");
                Path input = Path.of(value);
                String name = key.equals("settings") ? "requested.yaml" : key + ".txt";
                Path local = scratch.resolve(name);
                Files.copy(input, local);
                String hash = FollowupSupport.hash(local);
                if (!hash.equals(FollowupSupport.hash(input)))
                    throw new IOException("Input changed while staging --" + key);
                inputHashes.put(key, hash);
            }
            manifest.put("input_sha256", inputHashes);
            Path script = scratch.resolve("quantify.R");
            try (var stream = ArtmsOriginal.class.getResourceAsStream("/org/jlinalg/cli/artms/quantify.R")) {
                if (stream == null) throw new IOException("Reinstall OmicsMatic with its artMS worker");
                Files.copy(stream, script);
            }
            manifest.put("worker_sha256", FollowupSupport.hash(script));
            var command = new ArrayList<>(List.of(FollowupSupport.executable(options.getOrDefault("rscript", "Rscript")),
                    "--vanilla", script.toAbsolutePath().toString()));
            if (options.containsKey("r-library")) {
                Path lib = Path.of(options.get("r-library")).toAbsolutePath();
                if (!Files.isDirectory(lib)) throw new NoSuchFileException("Select an installed R package directory with --r-library");
                command.add(lib.toString());
            }
            int timeout = FollowupSupport.integer(options, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
            Process child;
            try {
                child = new ProcessBuilder(command).directory(scratch.toFile()).redirectErrorStream(true)
                        .redirectOutput(log.toFile()).start();
            } catch (IOException ex) {
                throw new VariantScoreAnalysis.Unavailable("Rscript could not start. Supply --rscript with an installed R executable");
            }
            try {
                child.getOutputStream().close();
                if (!child.waitFor(timeout, TimeUnit.SECONDS))
                    throw new IOException("artMS exceeded --timeout-seconds. Inspect original.log and adjust the limit");
            } finally {
                if (child.isAlive()) {
                    OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                    child.destroyForcibly().waitFor();
                }
            }
            Path reason = scratch.resolve("diagnostic.txt");
            String diagnostic = Files.isRegularFile(reason) ? Files.readString(reason).strip() : "Inspect original.log";
            if (child.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(diagnostic);
            if (child.exitValue() != 0) throw new IOException("Original artMS failed. " + diagnostic);
            Path results = scratch.resolve("results");
            if (!verify(results, manifest, warnings)) {
                Files.move(results, directory.getParent().resolve("unreportable"));
                throw new IOException("No protein contrast has a finite estimate and test P value. Inspect unreportable/comparisons.txt, group coverage and original.log");
            }
            Files.move(results, directory.resolve("results"));
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }

    static boolean verify(Path results, Map<String, Object> manifest, List<String> warnings) throws IOException {
        Path record = results.resolve("runtime.json");
        var runtime = RegenieRuntime.object(record);
        if (!"1.18.0".equals(runtime.get("artMS")) || !"4.8.7".equals(runtime.get("MSstats"))
                || !(runtime.get("sha256") instanceof Map<?, ?> hashes)
                || !hashes.keySet().equals(Set.copyOf(PRODUCTS)))
            throw new IOException("Incomplete artMS products or incompatible package versions. Inspect original.log");
        for (String name : PRODUCTS) {
            Path file = results.resolve(name);
            if (!Files.isRegularFile(file, LinkOption.NOFOLLOW_LINKS) || Files.size(file) == 0
                    || !FollowupSupport.hash(file).equals(hashes.get(name)))
                throw new IOException("Original output missing or changed: " + name);
        }
        if (!(runtime.get("comparisons") instanceof Number n) || n.longValue() < 1
                || !(runtime.get("tested") instanceof Number tested) || tested.longValue() < 0
                || tested.longValue() > n.longValue() || !(runtime.get("warnings") instanceof List<?> notes))
            throw new IOException("Invalid original artMS comparison counts or warnings");
        for (Object note : notes) {
            if (!(note instanceof String s)) throw new IOException("Invalid artMS warning");
            warnings.add(s);
        }
        manifest.put("runtime", runtime);
        if (tested.longValue() == 0) return false;
        if (tested.longValue() < n.longValue()) warnings.add((n.longValue() - tested.longValue())
                + " contrast rows lack a finite estimate or test. See results/comparisons.txt for their original values.");
        return true;
    }
}
