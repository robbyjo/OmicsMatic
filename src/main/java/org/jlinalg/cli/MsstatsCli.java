/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.TimeUnit;

final class MsstatsCli {
    private MsstatsCli() {}
    private static final String HELP = """
            msstats summarize-native --features features.tsv[.gz] --out NEW
                        [--normalization equalizeMedians|none|quantile]
            Java single-fraction light-label DDA with censoring, AFT and median polish.
            Review results/summaries.tsv and WARNINGS.md before comparing protein runs.
            See docs/literature/msstats/native-summary.md.
            msstats compare-native --runs protein-runs.tsv[.gz] --contrasts contrasts.tsv --out NEW
            msstats dda --features features.tsv[.gz] --contrasts contrasts.tsv --out NEW
                        [--normalization equalizeMedians|none|quantile] [--rscript EXE] [--r-library DIR]
                        [--condition-class character|factor] [--timeout-seconds 86400]
            Native input is log2 protein-level intensity with Protein, RUN, GROUP, SUBJECT, LogIntensities
            columns. Use the same SUBJECT ID across paired conditions, a unique RUN per injection,
            and different SUBJECT IDs for independent subjects. Native fits include paired measurements
            and technical replicates. Inspect the per-protein model and test DF in results/models.tsv.
            Optional counts are TotalGroupMeasurements, NumMeasuredFeature and NumImputedFeature.
            DDA requires MSstats 4.8.7 + MSstatsConvert 1.10.5 in R, and standard MSstats DDA feature columns.
            The first contrast column is Label, followed by one column per condition and signed zero-sum weights.
            DDA reads conditions as character by default. Choose factor to recreate a factor-valued R input;
            the contrast header must list conditions in the original factor level order.
            results/comparisons.tsv contains estimates, uncertainty, per-contrast BH and derived 95% t intervals.
            Missing inputs or R dependencies return SKIP3. Invalid inputs and unreportable analyses return FAIL2.
            Inspect WARNINGS.md and, for original runs, original.log. See docs/literature/msstats/SPIKEIN.md.
            """;
    private static final Set<String> ORIGINAL = Set.of("features","contrasts","out","normalization","rscript","r-library","timeout-seconds","condition-class");
    private static final Set<String> NATIVE = Set.of("runs","contrasts","out");
    private static final List<String> PRODUCTS = List.of("processed-features.tsv","protein-runs.tsv","comparisons.tsv",
            "models.tsv","processed.rds","fitted.rds");
    private static final String SETUP = "Install MSstats 4.8.7 and MSstatsConvert 1.10.5, then supply --rscript EXE and --r-library DIR.";
    private static final class Missing extends IOException {
        private static final long serialVersionUID = 1L;
        Missing(String message) { super(message); }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        String mode = args[0];
        if (mode.equals("summarize-native")) return MsstatsSummary.run(args,out,err);
        if (!mode.equals("dda") && !mode.equals("compare-native")) {
            err.println("FAIL2. Select msstats dda, summarize-native or compare-native. See msstats --help."); return 2;
        }
        boolean nativeFit = mode.equals("compare-native");
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),nativeFit ? NATIVE : ORIGINAL);
            String destination = FollowupSupport.required(opts,"out");
            int[] exit = {0};
            FollowupSupport.externalTransaction(Map.of("out",destination),"msstats-"+mode,(dir,manifest) -> {
                manifest.put("options",opts);
                manifest.put("msstats_version","4.8.7");
                List<String> warnings = new ArrayList<>();
                Path work = Files.createTempDirectory(dir,".msstats-");
                try {
                    Path input = file(opts,nativeFit ? "runs" : "features"), contrasts = file(opts,"contrasts");
                    if (Files.isSameFile(input,contrasts)) throw new IOException("Supply distinct data and contrast tables.");
                    Map<Path,String> fingerprints = Map.of(input,FollowupSupport.hash(input),contrasts,FollowupSupport.hash(contrasts));
                    manifest.put("input_sha256",Map.of(input.toString(),fingerprints.get(input),contrasts.toString(),fingerprints.get(contrasts)));
                    Path results = work.resolve("results");
                    boolean reportable;
                    if (nativeFit) {
                        Files.createDirectory(results);
                        reportable = MsstatsFixedEffects.compare(input,contrasts,results,warnings,manifest);
                    } else {
                        original(opts,input,contrasts,work,dir.resolve("original.log"),manifest);
                        reportable = verify(results,warnings,manifest);
                    }
                    RegenieRuntime.verify(fingerprints);
                    Files.move(results,dir.resolve("results"));
                    if (!reportable) {
                        exit[0] = 2;
                        warnings.add("FAIL2. Unreportable analysis. Inspect results/comparisons.tsv and check the replicate design and group coverage.");
                    }
                } catch (Missing e) {
                    exit[0] = 3;
                    manifest.put("analysis_status","skipped");
                    warnings.add("SKIP3. " + e.getMessage());
                } catch (InterruptedException e) {
                    Thread.currentThread().interrupt();
                    exit[0] = 2;
                    manifest.put("analysis_status","failed");
                    warnings.add("FAIL2. MSstats was interrupted. Rerun in a new output directory.");
                } catch (IllegalArgumentException | IllegalStateException | IOException | UncheckedIOException e) {
                    exit[0] = 2;
                    manifest.put("analysis_status","failed");
                    warnings.add("FAIL2. " + e.getMessage() + " Correct the input or runtime and retry in a new output directory.");
                } finally { PredictDbTraining.remove(work); }
                if (!warnings.isEmpty()) {
                    Files.write(dir.resolve("WARNINGS.md"),warnings);
                    warnings.forEach(err::println);
                }
            });
            if (exit[0] == 0) out.println("Wrote MSstats comparisons to " + Path.of(destination,"results","comparisons.tsv"));
            return exit[0];
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + " See msstats --help and use a new output directory.");
            return 2;
        }
    }

    private static Path file(Map<String,String> opts,String key) throws IOException {
        Path p = Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p) || !Files.isReadable(p)) throw new Missing("Supply a readable --" + key + " file: " + p);
        return p;
    }

    private static void original(Map<String,String> opts, Path features, Path contrasts, Path work,
                                 Path log, Map<String,Object> manifest) throws IOException, InterruptedException {
        String normalization = opts.getOrDefault("normalization","equalizeMedians");
        if (!Set.of("none","equalizeMedians","quantile").contains(normalization))
            throw new IOException("Select --normalization none, equalizeMedians or quantile.");
        String conditionClass = opts.getOrDefault("condition-class","character");
        if (!Set.of("character","factor").contains(conditionClass))
            throw new IOException("Select --condition-class character or factor (levels follow the contrast header).");
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        String runtime = FollowupSupport.executable(opts.getOrDefault("rscript",System.getenv().getOrDefault("MSSTATS_RSCRIPT","Rscript")));
        Path installed = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","msstats","4.8.7","library");
        String library = opts.getOrDefault("r-library",System.getenv().getOrDefault("MSSTATS_R_LIBRARY",Files.isDirectory(installed) ? installed.toString() : ""));
        Path script = work.resolve("workflow.R");
        try (var stream = MsstatsCli.class.getResourceAsStream("/org/jlinalg/omics/msstats/workflow.R")) {
            if (stream == null) throw new IOException("The MSstats workflow resource is missing. Rebuild the executable JAR.");
            Files.copy(stream,script);
        }
        manifest.put("workflow_sha256",FollowupSupport.hash(script));
        var builder = new ProcessBuilder(runtime,"--vanilla",script.toString(),"--features",features.toString(),
                "--contrasts",contrasts.toString(),"--normalization",normalization,"--condition-class",conditionClass,
                "--out",work.resolve("results").toString())
                .directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        if (!library.isEmpty()) {
            Path lib = Path.of(library).toAbsolutePath().normalize();
            if (!Files.isDirectory(lib)) throw new Missing("R library is unavailable at " + lib + ". " + SETUP);
            String previous = builder.environment().get("R_LIBS_USER");
            builder.environment().put("R_LIBS_USER",lib + (previous == null || previous.isBlank() ? "" : java.io.File.pathSeparator + previous));
        }
        Process process;
        try { process = builder.start(); }
        catch (IOException e) { throw new Missing("Unable to start R. " + SETUP + " " + e.getMessage()); }
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS))
                throw new IOException("MSstats exceeded --timeout-seconds. Inspect original.log and increase the limit if appropriate.");
            int status = process.exitValue();
            if (status == 3) throw new Missing(SETUP + " Inspect original.log for the unavailable dependency.");
            if (status != 0) throw new IOException("Original MSstats failed (exit " + status + "). Check feature values, contrast conditions, replicate IDs and original.log.");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
                process.waitFor();
            }
        }
    }

    private static boolean verify(Path results, List<String> warnings, Map<String,Object> manifest) throws IOException {
        if (!Files.isDirectory(results,LinkOption.NOFOLLOW_LINKS) || !regular(results.resolve("run.json")))
            throw new IOException("MSstats returned incomplete results. Inspect original.log.");
        try (var items = Files.list(results)) {
            if (items.count() != PRODUCTS.size()+1) throw new IOException("Unexpected or missing MSstats result file.");
        }
        var record = RegenieRuntime.object(results.resolve("run.json"));
        if (!"4.8.7".equals(record.get("version")) || !(record.get("outputs_sha256") instanceof Map<?,?> hashes)
                || !hashes.keySet().equals(Set.copyOf(PRODUCTS)) || !(record.get("warnings") instanceof List<?> notes)
                || notes.stream().anyMatch(x -> !(x instanceof String)))
            throw new IOException("Invalid MSstats version, output hashes or warnings in run.json.");
        for (String name : PRODUCTS) {
            Path file = results.resolve(name);
            if (!regular(file) || !FollowupSupport.hash(file).equals(hashes.get(name)))
                throw new IOException("Missing or checksum-mismatched MSstats output " + name);
        }
        String state = String.valueOf(record.get("status"));
        if (!Set.of("completed","completed-with-warnings","unreportable").contains(state)
                || state.equals("completed") != notes.isEmpty())
            throw new IOException("Inconsistent MSstats completion status and warnings.");
        notes.forEach(s -> warnings.add((String)s));
        manifest.put("analysis_status", state);
        return !state.equals("unreportable");
    }

    private static boolean regular(Path file) throws IOException {
        return Files.isRegularFile(file, LinkOption.NOFOLLOW_LINKS) && Files.size(file) > 0;
    }
}
