/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayDeque;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Runs the unmodified mvMAPIT R package for one phenotype and a full genotype background. */
final class MvmapitOriginalCli {
    private static final Map<String,String> ARCHIVES = Map.of(
            "2.0.3", "1028d173ec067a50a4157810b1040c1488cd0eedd699763403e826bebad564a9",
            "2.0.4", "4d274312d24f7df6c45767c61345fd6471c48b44c4fbdeac27857e01102ab1ba");
    private static final String SETUP = "Install the selected mvMAPIT release and its dependencies with "
            + "tools/literature/mvmapit/runtime_install.R, then supply --r-library DIR and a working --rscript PATH. "
            + "See docs/literature/mvmapit/ORIGINAL.md.";
    static final String HELP = """
            mvmapit univariate-original --genotypes X.tsv --phenotypes Y.tsv --trait NAME --out NEW
              [--covariates C1,C2] [--variants IDS.txt] [--test normal|davies|hybrid]
              [--threshold 0.05] [--accuracy 1e-8] [--cores 1] [--version 2.0.3|2.0.4]
              [--r-library DIR] [--rscript PATH] [--timeout-seconds 86400]
            X starts with variant, then one numeric genotype column per sample. Y starts with sample,
            followed by numeric traits/covariates. Sample IDs must match. List focal IDs one per line.
            All variable genotype rows contribute to the background. The default is mvMAPIT 2.0.3
            with a univariate normal test. Output results.tsv contains source p-values, PVE and status
            for each input row. Release 2.0.4 adds variance components and source standard errors.
            Inspect WARNINGS.md, runtime.tsv and original.log for setup or numerical diagnostics.
            """;

    private MvmapitOriginalCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("--help", "-h", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("genotypes", "phenotypes", "trait", "covariates",
                    "variants", "test", "threshold", "accuracy", "cores", "version", "r-library", "rscript",
                    "timeout-seconds", "out"));
            return VariantScoreAnalysis.execute("mvmapit", "univariate-original", opts, out, err,
                    (work, manifest, warnings) -> analyze(opts, work, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See mvmapit univariate-original --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> opts, Path work, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        String version = opts.getOrDefault("version", "2.0.3");
        if (!ARCHIVES.containsKey(version)) throw new IOException("Supported mvMAPIT versions are 2.0.3 and 2.0.4");
        String test = opts.getOrDefault("test", "normal");
        if (!Set.of("normal", "davies", "hybrid").contains(test)) throw new IOException("Choose normal, davies, or hybrid");
        double threshold = probability(opts.getOrDefault("threshold", "0.05"), true);
        double accuracy = probability(opts.getOrDefault("accuracy", "1e-8"), false);
        int cores = FollowupSupport.integer(opts, "cores", 1, 1, Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(opts, "timeout-seconds", 86400, 1, 604800);
        Path x = input(opts, "genotypes"), y = input(opts, "phenotypes");
        Path selected = opts.containsKey("variants") ? input(opts, "variants") : null;
        Map<Path,String> hashes = new LinkedHashMap<>();
        for (Path file : selected == null ? List.of(x, y) : List.of(x, y, selected))
            hashes.put(file, FollowupSupport.hash(file));
        String trait = FollowupSupport.required(opts, "trait");
        MvMapitData data = MvMapitData.read(x, y, trait, opts.get("covariates"), selected);
        boolean variableTrait = false;
        for (double value : data.phenotype()) if (value != data.phenotype()[0]) { variableTrait = true; break; }
        if (!variableTrait) throw new IOException("A constant phenotype cannot identify a variance component. Supply a variable trait");
        String supplied = opts.getOrDefault("r-library", System.getenv("MVMAPIT_R_LIBRARY"));
        String library = supplied == null || supplied.isBlank() ? "" : Path.of(supplied).toAbsolutePath().normalize().toString();
        if (!library.isEmpty() && !Files.isDirectory(Path.of(library)))
            throw new VariantScoreAnalysis.Unavailable("Missing requested R library. " + SETUP);
        String rscript = opts.getOrDefault("rscript", System.getenv().getOrDefault("MVMAPIT_RSCRIPT", "Rscript"));
        if (rscript.contains("/") || rscript.contains("\\")) rscript = Path.of(rscript).toAbsolutePath().normalize().toString();
        manifest.put("requested_mvmapit_release", version);
        manifest.put("reference_source_archive_sha256", ARCHIVES.get(version));
        manifest.put("genotype_sha256", hashes.get(x));
        manifest.put("phenotype_sha256", hashes.get(y));
        if (selected != null) manifest.put("focal_ids_sha256", hashes.get(selected));
        manifest.put("test", test);
        manifest.put("hybrid_threshold", threshold);
        manifest.put("davies_accuracy", accuracy);
        manifest.put("cores", cores);
        manifest.put("samples", data.sampleIds().size());
        manifest.put("background_input_variants", data.variantIds().size());
        manifest.put("trait", trait);
        manifest.put("covariates", data.covariateNames());

        Path stage = Files.createTempDirectory(work, ".original-");
        Path log = work.getParent().resolve("original.log");
        try {
            try (var resource = MvmapitOriginalCli.class.getResourceAsStream("/org/jlinalg/cli/mvmapit/original.R")) {
                if (resource == null) throw new IOException("Packaged mvMAPIT bridge missing. Restore the application JAR");
                Files.copy(resource, stage.resolve("original.R"));
            }
            try (var writer = Files.newBufferedWriter(stage.resolve("aligned.tsv"))) {
                for (int i = -1; i < data.covariates().length; i++) {
                    double[] row = i < 0 ? data.phenotype() : data.covariates()[i];
                    for (int j = 0; j < row.length; j++) {
                        if (j > 0) writer.write('\t');
                        writer.write(Double.toString(row[j]));
                    }
                    writer.newLine();
                }
            }
            try (var writer = Files.newBufferedWriter(stage.resolve("focal.txt"))) {
                for (int i = 0; i < data.selected().length; i++) {
                    if (data.selected()[i]) { writer.write(data.variantIds().get(i)); writer.newLine(); }
                }
            }
            ProcessBuilder launch = new ProcessBuilder(rscript, "--vanilla", stage.resolve("original.R").toString(),
                    library, version, stage.toString(), work.toString(), x.toString(), Integer.toString(data.sampleIds().size()),
                    trait, test, Double.toString(threshold), Double.toString(accuracy), Integer.toString(cores),
                    selected == null ? "all" : "subset").directory(stage.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
            Process process;
            try { process = launch.start(); }
            catch (IOException ex) { throw new VariantScoreAnalysis.Unavailable("Rscript could not start. " + SETUP); }
            try {
                process.getOutputStream().close();
                if (!process.waitFor(timeout, TimeUnit.SECONDS))
                    throw new IOException("Original mvMAPIT exceeded the timeout. Increase --timeout-seconds or reduce cohort size");
            } finally {
                if (process.isAlive()) { OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly); process.destroyForcibly(); }
            }
            if (process.exitValue() == 3) throw new VariantScoreAnalysis.Unavailable(diagnostic(log) + ". " + SETUP);
            if (process.exitValue() != 0) throw new IOException("Original mvMAPIT exited " + process.exitValue() + ". "
                    + diagnostic(log) + ". Inspect original.log and check genotype variation, phenotype variation and covariate rank");
            Path result = work.resolve("results.tsv");
            try (var lines = Files.lines(result)) {
                if (lines.count() != 1L + data.variantIds().size()) throw new IOException("Original result rows are incomplete");
            }
            for (var entry : hashes.entrySet()) if (!entry.getValue().equals(FollowupSupport.hash(entry.getKey())))
                throw new IOException("An input changed during fitting. Retry from an immutable copy");
            Path notes = work.resolve("upstream-warnings.txt");
            if (Files.exists(notes)) Files.readAllLines(notes).forEach(note -> warnings.add("Original mvMAPIT. " + note));
        } finally { FollowupSupport.removeTree(stage); }
    }

    private static Path input(Map<String,String> opts, String key) throws IOException {
        Path path = Path.of(FollowupSupport.required(opts, key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(path)) throw new IOException("Supply a readable file for --" + key);
        return path;
    }

    private static double probability(String text, boolean includeEndpoints) throws IOException {
        double value;
        try { value = Double.parseDouble(text); } catch (NumberFormatException ex) { value = Double.NaN; }
        if (!Double.isFinite(value) || (includeEndpoints ? value < 0 || value > 1 : value <= 0 || value >= 1))
            throw new IOException(includeEndpoints ? "--threshold must be between 0 and 1" : "--accuracy must be between 0 and 1 (exclusive)");
        return value;
    }

    private static String diagnostic(Path log) throws IOException {
        var tail = new ArrayDeque<String>();
        try (var lines = Files.lines(log)) {
            lines.filter(s -> !s.isBlank()).forEach(s -> {
                if (tail.size() == 4) tail.removeFirst();
                tail.addLast(s.substring(0, Math.min(400, s.length())));
            });
        }
        return String.join(" ", tail);
    }
}
