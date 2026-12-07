/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.concurrent.TimeUnit;

/** Run the pinned authors' Meta-SAIGE workflow on summary statistics and sparse gene LD matrices. */
final class MetaSaigeCli {
    private MetaSaigeCli() {}
    static final String SOURCE_SHA256 = "44040683b19dc1e7f6f0275e76618c7a3c0efbb6334ef2046fcd84bab24f4a44";
    private static final Set<String> OPTIONS = Set.of("cohorts", "chr", "trait", "groupfile", "annotations", "maf", "genes",
            "collapse-mac", "pval-cutoff", "gc-cutoff", "rscript", "r-library", "source", "timeout-seconds", "out");
    static final String HELP = """
            meta-saige run --cohorts TSV --chr CHROMOSOME --trait binary|continuous --out NEW
              [--groupfile FILE --annotations lof,missense_lof --maf 0.01,0.001] [--genes GCK,NPC1L1]
              [--collapse-mac 10 --pval-cutoff 0.01 --gc-cutoff 0.05]
              [--rscript Rscript --r-library DIR --source R/MetaSAIGE.R --timeout-seconds N]
            Each cohort TSV row specifies gwas, marker_info and ld_prefix; add ancestry for ancestry-specific collapse.
            Cases with missing or failed mask tests are identified in mask-coverage.tsv and WARNINGS.md.
            """ + MetaSaigeNative.HELP;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Set.of("--help", "-h", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        if (Set.of("combine-masks", "scan-results").contains(args[0])) return MetaSaigeNative.run(args, out, err);
        try {
            if (!"run".equals(args[0])) throw new IllegalArgumentException("Unknown meta-saige operation " + args[0]);
            Map<String,String> opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            int[] code = {0};
            FollowupSupport.externalTransaction(opts, "meta-saige-run", (stage, manifest) -> {
                List<String> warnings = new ArrayList<>();
                Map<String,Object> analysis = new LinkedHashMap<>();
                manifest.put("analysis", analysis);
                try {
                    original(opts, stage, analysis, warnings);
                } catch (NoSuchFileException missing) {
                    code[0] = 3;
                    warnings.add("SKIP3. " + missing.getMessage() + ". Restore the named input or runtime, then retry with a new --out.");
                } catch (Exception failure) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + failure.getMessage() + ". Check the input files and runtime.log, then retry with a new --out.");
                }
                if (code[0] != 0) Files.deleteIfExists(stage.resolve("results.tsv"));
                String status = code[0] == 3 ? "skipped" : code[0] == 2 ? "failed" :
                        warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status", status);
                manifest.put("warnings", warnings);
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"), String.join("\n\n", warnings) + "\n");
                Files.writeString(stage.resolve("analysis-status.json"), new Gson().toJson(Map.of(
                        "operation", args[0], "exit_code", code[0], "status", status)) + "\n");
            });
            Path dest = Path.of(opts.get("out"));
            if (Files.isRegularFile(dest.resolve("WARNINGS.md"))) err.print(Files.readString(dest.resolve("WARNINGS.md")));
            if (code[0] == 0) out.println("Wrote Meta-SAIGE results to " + dest);
            return code[0];
        } catch (Exception failure) {
            err.println("FAIL2. " + failure.getMessage() + ". See meta-saige --help.");
            return 2;
        }
    }

    private static String cutoff(Map<String,String> opts, String key, double fallback) {
        double value = FollowupSupport.number(opts, key, fallback);
        if (value < 0 || value > 1) throw new IllegalArgumentException("--" + key + " must be in [0, 1]");
        return Double.toString(value);
    }

    private static void original(Map<String,String> opts, Path stage, Map<String,Object> analysis, List<String> warnings) throws Exception {
        String chr = FollowupSupport.required(opts, "chr");
        if (chr.chars().anyMatch(Character::isWhitespace)) throw new IOException("--chr must be a single chromosome label");
        String trait = FollowupSupport.required(opts, "trait");
        if (!Set.of("binary", "continuous").contains(trait)) throw new IOException("--trait must be binary or continuous");
        String annotation = opts.getOrDefault("annotations", "");
        String maf = opts.getOrDefault("maf", "");
        String groups = "";
        if (opts.keySet().stream().anyMatch(Set.of("groupfile", "annotations", "maf")::contains)) {
            Path path = MetaSaigeInputs.file(Path.of(FollowupSupport.required(opts, "groupfile")), "SAIGE-GENE+ groupfile");
            MetaSaigeInputs.csv(FollowupSupport.required(opts, "annotations"), "--annotations");
            MetaSaigeInputs.maf(FollowupSupport.required(opts, "maf"));
            groups = path.toString();
            analysis.put("groupfile_sha256", FollowupSupport.hash(path));
        } else warnings.add("No groupfile or variant masks were supplied. Verify mask-coverage.tsv before interpreting the original ungrouped analysis.");
        String genes = opts.getOrDefault("genes", "");
        if (opts.containsKey("genes")) MetaSaigeInputs.csv(genes, "--genes");
        int collapse = FollowupSupport.integer(opts, "collapse-mac", 10, 0, Integer.MAX_VALUE);
        int timeout = FollowupSupport.integer(opts, "timeout-seconds", 0, 0, Integer.MAX_VALUE);
        String pval = cutoff(opts, "pval-cutoff", 0.01);
        String gc = cutoff(opts, "gc-cutoff", 0.05);
        Path manifest = MetaSaigeInputs.file(Path.of(FollowupSupport.required(opts, "cohorts")), "Cohort TSV");
        analysis.put("cohorts", MetaSaigeInputs.prepareCohorts(manifest, stage, analysis, warnings));

        Path prefix = Path.of(System.getProperty("user.home"), ".local", "opt", "omicsmatic", "meta-saige", "1.0");
        Path source = MetaSaigeInputs.file(Path.of(opts.getOrDefault("source", System.getenv().getOrDefault("META_SAIGE_SOURCE",
                prefix.resolve("R/MetaSAIGE.R").toString()))), "Publication release v1.0 R source (--source)");
        if (!SOURCE_SHA256.equals(FollowupSupport.hash(source))) throw new NoSuchFileException(
                "Restore R/MetaSAIGE.R from leelabsg/META_SAIGE tag v1.0, SHA-256 " + SOURCE_SHA256 + ", and pass --source");
        analysis.put("source_sha256", SOURCE_SHA256);
        analysis.put("source_commit", "83700615c97d1b0eb2603378af64b9a37c2e2465");
        Path privateLibrary = prefix.resolve("r-library");
        String library = opts.getOrDefault("r-library", Files.isDirectory(privateLibrary) ? privateLibrary.toString() : "");
        if (opts.containsKey("r-library") || !library.isEmpty()) {
            Path lib = Path.of(library).toAbsolutePath().normalize();
            if (library.isBlank() || !Files.isDirectory(lib)) throw new NoSuchFileException("Restore the requested --r-library directory " + lib);
            library = lib.toString();
        }
        Path worker = stage.resolve("run.R");
        try (var input = MetaSaigeCli.class.getResourceAsStream("/org/jlinalg/metasaige/run.R")) {
            if (input == null) throw new IOException("The packaged R bridge is missing. Rebuild the executable JAR");
            Files.copy(input, worker);
        }
        String rscript = FollowupSupport.executable(opts.getOrDefault("rscript", "Rscript"));
        ProcessBuilder builder = new ProcessBuilder(rscript, "--vanilla", worker.toString(), source.toString(),
                library, chr, trait, groups, annotation, maf, genes, Integer.toString(collapse), pval, gc);
        builder.directory(stage.toFile()).redirectErrorStream(true).redirectOutput(stage.resolve("runtime.log").toFile());
        Process process;
        try { process = builder.start(); }
        catch (IOException missing) {
            throw new NoSuchFileException("Rscript could not be started. Install R or select its executable using --rscript. " + missing.getMessage());
        }
        int exit;
        try {
            process.getOutputStream().close();
            if (timeout > 0 && !process.waitFor(timeout, TimeUnit.SECONDS))
                throw new IOException("Original Meta-SAIGE exceeded --timeout-seconds=" + timeout);
            exit = process.waitFor();
        } finally {
            if (process.isAlive()) {
                var children = OwnedProcesses.descendants(process).toList();
                children.forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly().waitFor();
                for (var child : children) if (child.isAlive()) child.onExit().get(10, TimeUnit.SECONDS);
            }
            Files.deleteIfExists(worker);
        }
        analysis.put("r_exit", exit);
        Path missing = stage.resolve("missing-runtime-or-input.txt");
        if (exit == 3 && Files.isRegularFile(missing)) throw new NoSuchFileException(Files.readString(missing).strip());
        for (String note : List.of("missing-ld.txt", "unlabeled-chromosome.txt", "runtime-warning.txt")) {
            if (Files.isRegularFile(stage.resolve(note)))
                warnings.add(Files.readString(stage.resolve(note)).strip() + " See runtime.log for the original R diagnostics.");
        }
        if (exit != 0) throw new IOException("Meta-SAIGE R process exited " + exit + "; see runtime.log");
        MetaSaigeResults.inspect(stage, chr, analysis, warnings);
    }
}
