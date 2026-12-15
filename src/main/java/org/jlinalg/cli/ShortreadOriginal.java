/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Executes Bioconductor's FASTQ qa and report methods inside the result transaction. */
final class ShortreadOriginal {
    static final Set<String> OPTIONS = Set.of("input", "out", "mode", "sample-size", "seed",
            "rscript", "r-library", "timeout-seconds");
    static final List<String> TABLES = List.of("read-counts", "base-calls", "read-quality-score",
            "base-quality", "align-quality", "frequent-sequences", "sequence-distribution",
            "per-cycle-base-calls", "per-cycle-quality", "per-tile-read-counts", "per-tile-quality",
            "adapter-contamination");

    private ShortreadOriginal() {}

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        Path input = Path.of(FollowupSupport.required(options, "input")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input) || !Files.isReadable(input))
            throw new NoSuchFileException("Supply a readable FASTQ with --input");
        if (input.getFileName().toString().chars().anyMatch(Character::isISOControl))
            throw new IOException("Use a FASTQ filename without control characters");
        String mode = options.getOrDefault("mode", "sampled");
        if (!Set.of("full", "sampled").contains(mode)) throw new IOException("--mode must be full or sampled");
        if (mode.equals("full") && (options.containsKey("seed") || options.containsKey("sample-size")))
            throw new IOException("Use --seed and --sample-size only with --mode sampled");
        int size = FollowupSupport.integer(options, "sample-size", 1_000_000, 1, Integer.MAX_VALUE);
        String seed = options.containsKey("seed") ? Integer.toString(
                FollowupSupport.integer(options, "seed", 1, 0, Integer.MAX_VALUE)) : "-";
        int timeout = FollowupSupport.integer(options, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        String library = "-";
        if (options.containsKey("r-library")) {
            Path path = Path.of(options.get("r-library")).toAbsolutePath().normalize();
            if (!Files.isDirectory(path)) throw new NoSuchFileException("Select an installed R library with --r-library");
            library = path.toString();
        }
        String inputHash = FollowupSupport.hash(input);
        manifest.put("input_sha256", inputHash);
        Path scratch = Files.createDirectory(dir.resolve("runtime"));
        Path log = dir.getParent().resolve("original.log");
        try {
            Path worker = scratch.resolve("qa.R");
            try (var stream = ShortreadOriginal.class.getResourceAsStream("/org/jlinalg/cli/shortread/qa.R")) {
                if (stream == null) throw new IOException("Reinstall OmicsMatic with its ShortRead QA worker");
                Files.copy(stream, worker);
            }
            manifest.put("worker_sha256", FollowupSupport.hash(worker));
            var command = List.of(FollowupSupport.executable(options.getOrDefault("rscript", "Rscript")),
                    "--vanilla", worker.toAbsolutePath().toString(), library, input.toString(),
                    mode, Integer.toString(size), seed);
            Process child;
            try {
                child = new ProcessBuilder(command).directory(scratch.toFile()).redirectErrorStream(true)
                        .redirectOutput(log.toFile()).start();
            } catch (IOException ex) {
                throw new VariantScoreAnalysis.Unavailable("Install R and Bioconductor ShortRead, or select Rscript with --rscript");
            }
            try {
                child.getOutputStream().close();
                if (!child.waitFor(timeout, TimeUnit.SECONDS))
                    throw new IOException("ShortRead exceeded --timeout-seconds. Inspect original.log and adjust the limit");
            } finally {
                if (child.isAlive()) {
                    OwnedProcesses.descendants(child).forEach(ProcessHandle::destroyForcibly);
                    child.destroyForcibly().waitFor();
                }
            }
            Path diagnostic = scratch.resolve("diagnostic.txt");
            String reason = Files.isRegularFile(diagnostic) ? Files.readString(diagnostic).strip() : "Inspect original.log";
            if (child.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(reason);
            if (child.exitValue() != 0) throw new IOException("Bioconductor ShortRead failed. " + reason);
            Path results = scratch.resolve("results");
            verify(results, mode, size, manifest, warnings);
            if (!inputHash.equals(FollowupSupport.hash(input))) throw new IOException("FASTQ changed during analysis");
            Files.move(results, dir.resolve("results"));
        } finally {
            FollowupSupport.removeTree(scratch);
        }
    }

    static void verify(Path results, String mode, int size, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        var runtime = RegenieRuntime.object(results.resolve("runtime.json"));
        if (!(runtime.get("ShortRead") instanceof String version) || version.isBlank()
                || !mode.equals(runtime.get("mode")) || !(runtime.get("warnings") instanceof List<?> notes))
            throw new IOException("Incomplete ShortRead runtime record. Inspect original.log");
        long total = ShortreadKallisto.count(runtime.get("reads"), "reads");
        long analyzed = ShortreadKallisto.count(runtime.get("reads_analyzed"), "reads_analyzed");
        if (total == 0 || analyzed != (mode.equals("full") ? total : Math.min(total, size)))
            throw new IOException("Whole-file and analyzed read counts disagree with the selected QA mode");
        for (String table : TABLES) requireFile(results.resolve(table + ".tsv"));
        for (String path : List.of("report/index.html", "report/QA.css", "report/image/bioclogo-small.gif", "qa.rds"))
            requireFile(results.resolve(path));
        var hashes = new LinkedHashMap<String,String>();
        try (var files = Files.walk(results)) {
            for (Path file : files.filter(f -> !Files.isDirectory(f, LinkOption.NOFOLLOW_LINKS)).sorted().toList()) {
                requireFile(file);
                hashes.put(results.relativize(file).toString().replace('\\', '/'), FollowupSupport.hash(file));
            }
        }
        for (Object note : notes) warnings.add("ShortRead warning. " + note + ". See original.log.");
        if (analyzed < total)
            warnings.add("ShortRead summarized " + analyzed + " of " + total
                    + " reads. Use --mode full for whole-file base, quality and sequence summaries.");
        manifest.put("runtime", runtime);
        manifest.put("result_sha256", hashes);
    }

    private static void requireFile(Path path) throws IOException {
        if (!Files.isRegularFile(path, LinkOption.NOFOLLOW_LINKS) || Files.size(path) == 0)
            throw new IOException("Missing or empty ShortRead output " + path.getFileName() + ". Inspect original.log");
    }
}
