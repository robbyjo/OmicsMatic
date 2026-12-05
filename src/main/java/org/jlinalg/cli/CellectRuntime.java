/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Execute the pinned original programs and verify the artifacts presented to a CLI caller. */
final class CellectRuntime {
    private CellectRuntime() {}
    static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String message) { super(message); }
    }

    static void execute(String operation, Map<String,String> options, Path work, Path log,
                        Map<String,Object> manifest) throws IOException {
        String configured = options.getOrDefault("runtime", System.getenv("CELLECT_RUNTIME"));
        Path runtime = configured == null ? Path.of(System.getProperty("user.home"), ".local", "opt", "omicsmatic", "cellect", "1.3.0")
                : Path.of(configured).toAbsolutePath().normalize();
        if (!Files.isDirectory(runtime)) throw new Unavailable("Install the CELLECT 1.3.0 runtime on Linux as described in docs/literature/cellect/WORKFLOW.md, then supply --runtime DIR or CELLECT_RUNTIME. Searched " + runtime);
        String python = FollowupSupport.executable(options.getOrDefault("python", System.getenv().getOrDefault("CELLECT_PYTHON", "python3")));
        Path script = work.resolve("workflow.py");
        try (InputStream resource = CellectRuntime.class.getResourceAsStream(CellectCli.RESOURCE)) {
            if (resource == null) throw new IOException("Restore the complete OmicsMatic JAR containing " + CellectCli.RESOURCE);
            Files.copy(resource, script);
        }
        manifest.put("workflow_sha256", FollowupSupport.hash(script));
        List<String> cmd = new ArrayList<>(List.of(python, "-B", script.toString(), operation,
                "--runtime", runtime.toRealPath().toString(), "--out", work.resolve("results").toString()));
        options.forEach((key, value) -> {
            if (!Set.of("out", "python", "runtime", "backend", "timeout-seconds").contains(key)) {
                cmd.add("--" + key);
                cmd.add(value);
            }
        });
        ProcessBuilder builder = new ProcessBuilder(cmd).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("PYTHONNOUSERSITE", "1");
        builder.environment().put("PYTHONDONTWRITEBYTECODE", "1");
        Process process;
        try { process = builder.start(); }
        catch (IOException e) { throw new Unavailable("Install Python 3 or supply --python EXE to start the CELLECT bridge. " + e.getMessage()); }
        try {
            int timeout = FollowupSupport.integer(options, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
            if (!process.waitFor(timeout, TimeUnit.SECONDS))
                throw new IOException("CELLECT exceeded --timeout-seconds " + timeout + ". Inspect original.log and the available CPU and memory.");
            if (process.exitValue() != 0) {
                String detail = tail(log) + " See original.log.";
                if (process.exitValue() == 3) throw new Unavailable(detail);
                throw new IOException("Original CELLECT exited " + process.exitValue() + ". " + detail);
            }
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            throw new IOException("Interrupted while waiting for original CELLECT.", e);
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly().onExit().join();
            }
        }
    }

    private static String tail(Path log) throws IOException {
        try (RandomAccessFile input = new RandomAccessFile(log.toFile(), "r")) {
            byte[] end = new byte[(int)Math.min(3000, input.length())];
            input.seek(input.length() - end.length);
            input.readFully(end);
            return new String(end, StandardCharsets.UTF_8).strip();
        }
    }

    static String checkResults(String operation, Path results, List<String> warnings) throws IOException {
        if (!Files.isDirectory(results, LinkOption.NOFOLLOW_LINKS))
            throw new IOException("CELLECT produced no result directory.");
        try (var entries = Files.walk(results)) {
            for (Path p : entries.toList())
                if (!Files.isDirectory(p, LinkOption.NOFOLLOW_LINKS) && !Files.isRegularFile(p, LinkOption.NOFOLLOW_LINKS))
                    throw new IOException("Unexpected non-regular CELLECT result at " + p);
        }
        Map<?,?> run = RegenieRuntime.object(results.resolve("run.json"));
        if (!CellectCli.VERSION.equals(run.get("version")) || !operation.equals(run.get("operation"))
                || !(run.get("status") instanceof String status)
                || !Set.of("completed", "completed-with-warnings", "unreportable").contains(status)
                || !(run.get("warnings") instanceof List<?> notes)
                || notes.stream().anyMatch(v -> !(v instanceof String s) || s.isBlank())
                || status.equals("completed") != notes.isEmpty())
            throw new IOException("The CELLECT result has an inconsistent version, operation, status or warning list.");
        for (Object note : notes) warnings.add(note.toString());
        switch (operation) {
            case "map-genes" -> {
                requireFile(results.resolve("specificity.csv"));
                requireFile(results.resolve("crosswalk.tsv"));
                if (!(run.get("included") instanceof Number n) || n.longValue() < 0
                        || (n.longValue() == 0) != status.equals("unreportable"))
                    throw new IOException("The gene-mapping status and reported gene count disagree.");
            }
            case "annotate" -> checkAnnotation(results);
            case "ld-scores" -> {
                Path scores = results.resolve("scores");
                if (!Files.isDirectory(scores)) throw new IOException("Missing reusable chromosome LD-score directory.");
                try (var children = Files.walk(scores)) {
                    if (children.noneMatch(p -> p.getFileName().toString().endsWith(".l2.ldscore.gz") && Files.isRegularFile(p)))
                        throw new IOException("Missing per-chromosome LDSC score output.");
                }
            }
            case "prioritize" -> {
                requireFile(results.resolve("original.cell_type_results.txt"));
                status = checkEstimates(results.resolve("prioritization.tsv"), status, warnings);
            }
            default -> throw new IOException("Unknown CELLECT result operation: " + operation);
        }
        return status;
    }

    static void verifyOriginalProducts(Path results) throws IOException {
        Map<?,?> run = RegenieRuntime.object(results.resolve("run.json"));
        if (!(run.get("outputs_sha256") instanceof Map<?,?> expected) || expected.isEmpty())
            throw new IOException("The original CELLECT workflow omitted its output checksums.");
        Set<String> seen = new HashSet<>();
        try (var files = Files.walk(results)) {
            for (Path file : files.filter(Files::isRegularFile).toList()) {
                String name = results.relativize(file).toString().replace(File.separatorChar, '/');
                if (name.equals("run.json")) continue;
                if (!FollowupSupport.hash(file).equals(expected.get(name)))
                    throw new IOException("Missing or incorrect original workflow checksum for " + name);
                seen.add(name);
            }
        }
        if (!seen.equals(expected.keySet())) throw new IOException("Missing output listed in the original CELLECT manifest.");
    }

    private static void requireFile(Path file) throws IOException {
        if (!Files.isRegularFile(file, LinkOption.NOFOLLOW_LINKS) || Files.size(file) == 0)
            throw new IOException("Missing or empty CELLECT output " + file.getFileName());
    }

    private static void checkAnnotation(Path results) throws IOException {
        for (String name : List.of("annotation.tsv.gz", "control.tsv.gz", "variants.tsv.gz")) {
            Path file = results.resolve(name);
            requireFile(file);
            try (var reader = FollowupSupport.textReader(file)) {
                String header = reader.readLine();
                if (header == null || header.isBlank() || reader.readLine() == null)
                    throw new IOException("Incomplete SNP annotation table " + name);
            }
        }
    }

    private static String checkEstimates(Path table, String status, List<String> warnings) throws IOException {
        requireFile(table);
        Set<String> names = new HashSet<>();
        int invalid = 0;
        try (var reader = Files.newBufferedReader(table)) {
            if (!"annotation\tbeta\tbeta_se\tpvalue".equals(reader.readLine()))
                throw new IOException("Invalid prioritization.tsv header.");
            for (String line; (line = reader.readLine()) != null;) {
                String[] row = line.split("\t", -1);
                if (row.length != 4 || row[0].isBlank() || !names.add(row[0]))
                    throw new IOException("Missing or repeated cell-type label or malformed prioritization row.");
                double effect = statisticalValue(row[1]), se = statisticalValue(row[2]), p = statisticalValue(row[3]);
                if (!Double.isFinite(effect) || !Double.isFinite(se) || se <= 0 || !(p >= 0 && p <= 1)) invalid++;
            }
        }
        if (names.isEmpty() || invalid > 0) {
            warnings.add("CELLECT reported " + (names.size() - invalid) + " usable estimates among " + names.size()
                    + " cell types. Inspect original.cell_type_results.txt and the LD regression diagnostics before interpreting these results.");
            if (invalid == names.size()) return "unreportable";
            if (status.equals("completed")) return "completed-with-warnings";
        }
        return status;
    }

    private static double statisticalValue(String field) throws IOException {
        if (Set.of("", "na", "nan", "inf", "-inf", "+inf").contains(field.toLowerCase(Locale.ROOT))) return Double.NaN;
        try { return Double.parseDouble(field); }
        catch (NumberFormatException e) { throw new IOException("Malformed numeric cell-type coefficient, SE or P value: " + field, e); }
    }
}
