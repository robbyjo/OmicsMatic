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
import java.util.concurrent.TimeUnit;

/** Pretrained DeepRVAT rare-variant gene impairment scoring. */
final class DeepRvatCli {
    private DeepRvatCli() {}
    private static final List<String> INPUTS = List.of("genotypes", "variants", "annotations", "genes");
    private static final Set<String> OUTPUTS = Set.of("burdens.npy", "mean-burden.npy", "genes.tsv", "samples.tsv", "repeats.tsv");
    private static final String GUIDE = "See docs/literature/deeprvat/WORKFLOW.md.";
    private static final String INSTALL = "Install the documented DeepRVAT CPU runtime and pinned models, then set --python or DEEPRVAT_PYTHON. " + GUIDE;
    private static final String HELP = """
            deeprvat score --genotypes GENOTYPES.h5 --variants VARIANTS.parquet
              --annotations ANNOTATIONS.parquet --genes GENES.parquet --out NEW
              [--chunks 5] [--batch-size 16] [--max-maf 0.001] [--min-cadd 5] [--python PYTHON]
              [--grouping source|individual] [--timeout-seconds 86400] [--export-native-inputs true|false]

            deeprvat prepare --genotypes GENOTYPES.h5 --variants VARIANTS.parquet
              --annotations ANNOTATIONS.parquet --genes GENES.parquet --out NEW
              [--chunks 5] [--batch-size 16] [--max-maf 0.001] [--min-cadd 5] [--python PYTHON] [--timeout-seconds 86400]

            Score rare variants using the published pretrained human DeepRVAT ensemble.
            Supply the original DeepRVAT HDF5 and Parquet formats with the trained 34 annotations.
            Results include sample, gene and repeat labels, a float32 score array for each repeat
            and the mean over repeats. Source grouping reproduces the authors’ software, including mixed
            output channels 1 and 2. Individual grouping weights each of the 30 checkpoints equally.
            Record grouping, sample order and batch size when comparing scores.
            Use prepare to produce padded inputs for Java scoring without running the original ensemble.
            Use score --export-native-inputs true to retain those batches alongside original scores.
            Use deeprvat score-native --help for the native scoring command.
            Exit 3 skips an unavailable input or runtime. Exit 2 reports invalid input or a failed run.
            Read WARNINGS.md and original.log for recovery instructions.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("score-native"))
            return DeepRvatNativeCli.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            boolean prepare = args[0].equals("prepare");
            if (!prepare && !args[0].equals("score")) throw new IOException("Choose prepare, score or score-native.");
            String destination = destination(args);
            int[] exit = {2};
            FollowupSupport.externalTransaction(Map.of("out", destination), "deeprvat-" + args[0], (dir, manifest) -> {
                var warnings = new ArrayList<String>();
                Path work = Files.createTempDirectory(dir, ".deeprvat-");
                try {
                    var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of(
                            "genotypes", "variants", "annotations", "genes", "out", "chunks", "batch-size", "max-maf",
                            "min-cadd", "python", "timeout-seconds", "export-native-inputs", "grouping"));
                    manifest.put("options", opts);
                    execute(opts, work, dir.resolve("original.log"), prepare, manifest, warnings);
                    Files.move(work.resolve("results"), dir.resolve("results"));
                    exit[0] = 0;
                } catch (Unavailable e) {
                    exit[0] = 3;
                    warnings.add(0, "SKIP3. " + e.getMessage());
                } catch (IOException | IllegalArgumentException e) {
                    warnings.add(0, "FAIL2. " + e.getMessage() + " Correct the reported problem and retry with a new output directory.");
                } finally {
                    PredictDbTraining.remove(work);
                }
                manifest.put("analysis_status", switch (exit[0]) {
                    case 3 -> "skipped";
                    case 2 -> "failed";
                    default -> warnings.isEmpty() ? "completed" : "completed-with-warnings";
                });
                if (!warnings.isEmpty()) {
                    Files.write(dir.resolve("WARNINGS.md"), warnings);
                    warnings.forEach(err::println);
                }
            });
            if (exit[0] == 0) out.println("Wrote DeepRVAT " + (prepare ? "native inputs" : "gene impairment scores")
                    + " to " + Path.of(destination, "results"));
            return exit[0];
        } catch (Exception e) {
            err.println("DeepRVAT FAIL2. " + e.getMessage() + " Check deeprvat --help and select a new writable output directory.");
            return 2;
        }
    }

    private static String destination(String[] args) throws IOException {
        String result = null;
        for (int i = 1; i < args.length; i++) {
            if (!args[i].equals("--out")) continue;
            if (result != null || ++i == args.length || args[i].isBlank() || args[i].startsWith("--"))
                throw new IOException("Supply one --out NEW directory.");
            result = args[i];
        }
        if (result == null) throw new IOException("Supply --out NEW.");
        return result;
    }

    private static void execute(Map<String,String> opts, Path work, Path log, boolean prepare, Map<String,Object> manifest,
                              List<String> warnings) throws IOException {
        int chunks = FollowupSupport.integer(opts, "chunks", 5, 1, Integer.MAX_VALUE);
        int batch = FollowupSupport.integer(opts, "batch-size", 16, 1, Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(opts, "timeout-seconds", 86400, 1, Integer.MAX_VALUE);
        double maf = FollowupSupport.number(opts, "max-maf", 0.001);
        double cadd = FollowupSupport.number(opts, "min-cadd", 5.0);
        if (!(maf > 0 && maf <= 1)) throw new IOException("--max-maf must be greater than zero and at most one.");
        boolean export = FollowupSupport.bool(opts, "export-native-inputs", prepare);
        if (prepare && !export) throw new IOException("The prepare command requires native input export. Omit --export-native-inputs false.");

        Path script = work.resolve("score.py");
        Path results = work.resolve("results");
        String defaultPython = Path.of(System.getProperty("user.home"), ".local", "opt", "omicsmatic",
                "deeprvat", "1.0.0", "bin", "python").toString();
        String python = FollowupSupport.executable(opts.getOrDefault("python",
                System.getenv().getOrDefault("DEEPRVAT_PYTHON", defaultPython)));
        var command = new ArrayList<>(List.of(python, "-B", script.toString(), "--out", results.toString(),
                "--chunks", Integer.toString(chunks), "--batch-size", Integer.toString(batch), "--max-maf", Double.toString(maf), "--min-cadd", Double.toString(cadd)));
        if (!prepare) {
            String grouping = opts.getOrDefault("grouping", "source");
            if (!Set.of("source", "individual").contains(grouping)) throw new IOException("--grouping must be source or individual.");
            command.add("--grouping");
            command.add(grouping);
            manifest.put("grouping", grouping);
        } else if (opts.containsKey("grouping")) {
            throw new IOException("Use --grouping with score or score-native. Preparation only constructs inputs.");
        }
        if (export) command.add("--export-native-inputs");
        if (prepare) command.add("--prepare-only");
        var files = new LinkedHashMap<Path,String>();
        var hashes = new LinkedHashMap<String,String>();
        for (String key : INPUTS) {
            Path file = Path.of(FollowupSupport.required(opts, key));
            if (!Files.isRegularFile(file) || !Files.isReadable(file)) throw new Unavailable("Restore the readable --" + key + " file at " + file + ".");
            file = file.toRealPath();
            String hash = FollowupSupport.hash(file);
            files.put(file, hash);
            hashes.put(key, hash);
            command.add("--" + key);
            command.add(file.toString());
        }
        manifest.put("input_sha256", hashes);
        manifest.put("engine", prepare ? "original-deeprvat-data-loader" : "original-pretrained-deeprvat-cpu");
        try (var stream = DeepRvatCli.class.getResourceAsStream("/org/jlinalg/omics/deeprvat/score.py")) {
            if (stream == null) throw new IOException("Missing DeepRVAT score.py. Restore the complete OmicsMatic JAR.");
            Files.copy(stream, script);
        }
        manifest.put("workflow_sha256", FollowupSupport.hash(script));
        var builder = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("PYTHONNOUSERSITE", "1");
        Process process;
        try { process = builder.start(); }
        catch (IOException e) { throw new Unavailable(INSTALL + " " + e.getMessage()); }
        try {
            if (!process.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("DeepRVAT exceeded --timeout-seconds. Inspect original.log.");
            if (process.exitValue() != 0) {
                String detail = lastDiagnostic(log);
                if (process.exitValue() == 3) throw new Unavailable(detail + " " + INSTALL);
                throw new IOException("DeepRVAT exited " + process.exitValue() + ". " + detail + " Inspect original.log.");
            }
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            throw new IOException("DeepRVAT scoring interrupted. Inspect original.log.", e);
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly().onExit().join();
            }
        }
        verifyResults(results, export, prepare, manifest, warnings);
        RegenieRuntime.verify(files);
    }

    private static String lastDiagnostic(Path log) throws IOException {
        String last = "";
        try (var reader = Files.newBufferedReader(log)) {
            for (String line; (line = reader.readLine()) != null;) if (!line.isBlank()) last = line.strip();
        }
        return last.substring(0, Math.min(last.length(), 1500));
    }

    static void verifyResults(Path results, boolean export, boolean prepare, Map<String,Object> manifest, List<String> warnings) throws IOException {
        if (!Files.isDirectory(results, LinkOption.NOFOLLOW_LINKS)) throw new IOException("Missing DeepRVAT results directory.");
        Path report = results.resolve("run.json");
        if (!Files.isRegularFile(report, LinkOption.NOFOLLOW_LINKS) || Files.size(report) > 64L * 1024 * 1024)
            throw new IOException("Missing or oversized DeepRVAT run.json.");
        Map<?,?> run = RegenieRuntime.object(report);
        Set<String> requiredOutputs = prepare ? Set.of() : OUTPUTS;
        if (!(run.get("warnings") instanceof List<?> messages) || messages.stream().anyMatch(x -> !(x instanceof String))
                || !((messages.isEmpty() ? "completed" : "completed-with-warnings").equals(run.get("status")))
                || !(run.get("outputs_sha256") instanceof Map<?,?> hashes) || !hashes.keySet().equals(requiredOutputs))
            throw new IOException("Invalid DeepRVAT completion record or incomplete score file list.");
        var dimensions = new ArrayList<Integer>();
        for (String key : List.of("sample_count", "gene_count", "repeat_count")) {
            if (!(run.get(key) instanceof Long n) || n < 1 || n > Integer.MAX_VALUE) throw new IOException("Invalid DeepRVAT dimension " + key);
            manifest.put(key, n);
            dimensions.add(n.intValue());
        }
        if (dimensions.get(2) != 30) throw new IOException("The published DeepRVAT ensemble requires all 30 repeat scores.");
        if (!prepare) {
            for (String name : OUTPUTS) verifyFile(results.resolve(name), hashes.get(name));
            verifyShape(results.resolve("burdens.npy"), dimensions);
            verifyShape(results.resolve("mean-burden.npy"), dimensions.subList(0, 2));
            var axes = List.of("samples.tsv", "genes.tsv", "repeats.tsv");
            for (int i = 0; i < axes.size(); i++) {
                try (var lines = Files.lines(results.resolve(axes.get(i)))) {
                    if (lines.count() != dimensions.get(i).longValue() + 1L)
                        throw new IOException("DeepRVAT axis length differs from the score matrix: " + axes.get(i));
                }
            }
        }
        var entries = new java.util.HashSet<>(requiredOutputs);
        entries.add("run.json");
        if (export) entries.add("native-inputs");
        try (var children = Files.list(results)) {
            if (!children.map(p -> p.getFileName().toString()).collect(java.util.stream.Collectors.toSet()).equals(entries))
                throw new IOException("Unexpected files or missing outputs in the DeepRVAT results directory.");
        }
        if (run.containsKey("native_input_sha256") && !(run.get("native_input_sha256") instanceof Map<?,?>))
            throw new IOException("Invalid native input hash manifest.");
        Map<?,?> exported = run.get("native_input_sha256") instanceof Map<?,?> bundle ? bundle : Map.of();
        if (export != !exported.isEmpty()) throw new IOException("Native input export differs from the requested operation.");
        if (export) {
            Path root = results.resolve("native-inputs");
            if (!Files.isDirectory(root, LinkOption.NOFOLLOW_LINKS)) throw new IOException("Missing native-inputs directory.");
            if (!exported.keySet().containsAll(List.of("samples.tsv", "genes.tsv", "manifest.json")))
                throw new IOException("Missing manifest or axis labels from the native input bundle.");
            var remaining = new java.util.HashSet<>(exported.keySet());
            try (var paths = Files.walk(root)) {
                for (var it = paths.iterator(); it.hasNext();) {
                    Path file = it.next();
                    if (Files.isDirectory(file, LinkOption.NOFOLLOW_LINKS)) continue;
                    String name = root.relativize(file).toString().replace(java.io.File.separatorChar, '/');
                    if (!remaining.remove(name)) throw new IOException("Unexpected native input export: " + name);
                    verifyFile(file, exported.get(name));
                }
            }
            if (!remaining.isEmpty()) throw new IOException("Missing native input export: " + remaining.iterator().next());
            var bundle = DeepRvatNativeCli.readManifest(root.resolve("manifest.json"));
            if (!exported.get("samples.tsv").equals(bundle.get("samples_sha256"))
                    || !exported.get("genes.tsv").equals(bundle.get("genes_sha256"))
                    || !(bundle.get("batches") instanceof List<?> batches) || batches.isEmpty())
                throw new IOException("The native input manifest must identify both axes and the exported batches.");
            for (Object entry : batches)
                if (!(entry instanceof Map<?,?> batch) || !(batch.get("file") instanceof String name)
                        || !(batch.get("sha256") instanceof String hash) || !hash.equals(exported.get(name)))
                    throw new IOException("Native input batch and run report checksums disagree.");
        }
        for (Object message : messages) warnings.add("WARNING. " + message);
    }

    private static void verifyShape(Path file, List<Integer> shape) throws IOException {
        var array = PopsWorkflowNpy.inspect(file, 65536, Long.MAX_VALUE, 3);
        if (!array.isLittleEndianContiguousFloat32() || array.dimensions() != shape.size())
            throw new IOException("Expected a contiguous float32 DeepRVAT score array: " + file.getFileName());
        for (int i = 0; i < shape.size(); i++)
            if (array.dimension(i) != shape.get(i)) throw new IOException("DeepRVAT score array shape differs: " + file.getFileName());
    }

    private static void verifyFile(Path p, Object expected) throws IOException {
        if (!Files.isRegularFile(p, LinkOption.NOFOLLOW_LINKS) || Files.size(p) == 0 || !FollowupSupport.hash(p).equals(expected))
            throw new IOException("Missing or changed DeepRVAT output: " + p.getFileName());
    }

    private static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String message) { super(message); }
    }
}
