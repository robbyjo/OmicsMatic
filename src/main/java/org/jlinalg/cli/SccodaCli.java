/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;
import org.yaml.snakeyaml.LoaderOptions;
import org.yaml.snakeyaml.Yaml;
import org.yaml.snakeyaml.constructor.SafeConstructor;

final class SccodaCli {
    private SccodaCli() {}
    private static final String RESOURCE = "/org/jlinalg/omics/sccoda/workflow.py";
    private static final Set<String> FILES = Set.of("effects.tsv","intercepts.tsv","effect-statistics.tsv","posterior.nc");
    private static final Set<String> FIT_OPTIONS = Set.of("counts","covariates","formula","reference","reference-absence",
            "draws","burnin","adapt-steps","leapfrog","step-size","fdr","seed","timeout-seconds","python","out");
    private static final Set<String> AGG_OPTIONS = Set.of("cells","sample-column","cell-type-column","out");
    private static final String INSTALL = "Install the documented scCODA 0.1.9 CPU environment and set --python or SCCODA_PYTHON. See docs/literature/sccoda/WORKFLOW.md.";
    private static final String HELP = """
            sccoda aggregate --cells CELLS.tsv[.gz] --out NEW [--sample-column sample_id]
              [--cell-type-column cell_type] [--covariate FIELD ...]
              Count cells by biological sample and cell type in Java. Repeat --covariate for each sample-level column.
            sccoda fit --counts COUNTS.tsv --covariates DESIGN.tsv --formula 'Condition' --out NEW
              [--reference automatic|CELL_TYPE|INDEX] [--baseline FIELD=LEVEL ...] [--reference-absence 0.05]
              [--draws 20000] [--burnin 5000] [--adapt-steps N] [--leapfrog 10] [--step-size 0.01]
              [--fdr 0.05] [--seed 1] [--python PYTHON] [--timeout-seconds 86400]
              Run the original scCODA 0.1.9 HMC model. Counts and design each begin with sample_id.
            sccoda effects --statistics EFFECT-STATISTICS.tsv --out NEW [--fdr 0.05]
              Recompute credible-effect decisions in Java from a saved fit.
            Exit 3 skips an unavailable input or runtime. Exit 2 reports invalid inputs or a failed run.
            Inspect WARNINGS.md, the manifest and original.log when present.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("effects")) {
            return SccodaEffectsCli.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        }
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        String operation = args[0];
        try {
            if (!Set.of("fit","aggregate").contains(operation)) throw new IOException("Choose aggregate, fit or effects.");
            String destination = null;
            for (int i = 1; i < args.length; i++) {
                if (!args[i].equals("--out")) continue;
                if (destination != null || i + 1 >= args.length || args[i + 1].startsWith("--")) throw new IOException("Use one --out NEW.");
                destination = args[++i];
            }
            if (destination == null || destination.isBlank()) throw new IOException("Supply --out NEW.");
            int[] status = {2};
            FollowupSupport.externalTransaction(Map.of("out", destination), "sccoda-" + operation, (dir, manifest) -> {
                var warnings = new ArrayList<String>();
                Path work = Files.createTempDirectory(dir, ".sccoda-");
                try {
                    boolean fit = operation.equals("fit");
                    String repeatedFlag = fit ? "--baseline" : "--covariate";
                    var repeated = new ArrayList<String>();
                    var ordinary = new ArrayList<String>();
                    for (int i = 1; i < args.length; i++) {
                        if (args[i].equals(repeatedFlag)) {
                            if (++i >= args.length || args[i].isBlank() || args[i].startsWith("--")) throw new IOException(repeatedFlag + " requires a value.");
                            repeated.add(args[i]);
                        } else ordinary.add(args[i]);
                    }
                    var opts = FollowupSupport.options(ordinary.toArray(String[]::new), fit ? FIT_OPTIONS : AGG_OPTIONS);
                    manifest.put("options", opts);
                    manifest.put(fit ? "factor_baselines" : "covariate_columns", repeated);
                    manifest.put("source_version", "0.1.9");
                    Path results = work.resolve("results");
                    if (fit) runFit(opts, repeated, work, results, dir.resolve("original.log"), manifest, warnings);
                    else {
                        Path cells = input(opts, "cells");
                        var digest = Map.of(cells, FollowupSupport.hash(cells));
                        Files.createDirectory(results);
                        SccodaAggregate.write(cells, opts.getOrDefault("sample-column", "sample_id"),
                                opts.getOrDefault("cell-type-column", "cell_type"), repeated, results, manifest, warnings);
                        RegenieRuntime.verify(digest);
                        manifest.put("input_sha256", Map.of("cells", digest.get(cells)));
                        manifest.put("engine", "native-java");
                    }
                    Files.move(results, dir.resolve("results"));
                    status[0] = 0;
                } catch (Unavailable | NoSuchFileException | AccessDeniedException e) {
                    status[0] = 3;
                    warnings.add("SKIP3. " + e.getMessage());
                } catch (IOException | IllegalArgumentException e) {
                    warnings.add("FAIL2. " + e.getMessage() + " Correct the reported problem and rerun with a new output directory.");
                } finally {
                    PredictDbTraining.remove(work);
                }
                manifest.put("analysis_status", status[0] == 3 ? "skipped" : status[0] == 2 ? "failed"
                        : warnings.isEmpty() ? "completed" : "completed-with-warnings");
                if (!warnings.isEmpty()) { Files.write(dir.resolve("WARNINGS.md"), warnings); warnings.forEach(err::println); }
            });
            if (status[0] == 0) out.println("Wrote scCODA results to " + Path.of(destination, "results"));
            return status[0];
        } catch (Exception e) {
            err.println("SCCODA FAIL2. " + e.getMessage() + " Check sccoda --help and select a new writable output directory.");
            return 2;
        }
    }

    private static Path input(Map<String,String> opts, String key) throws IOException {
        Path path = Path.of(FollowupSupport.required(opts,key));
        if (!Files.isRegularFile(path) || !Files.isReadable(path)) throw new Unavailable("Restore the readable --" + key + " table at " + path);
        return path.toRealPath();
    }

    private static void runFit(Map<String,String> opts, List<String> baselines, Path work, Path results, Path log,
                               Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path counts = input(opts, "counts"), covariates = input(opts, "covariates");
        String formula = FollowupSupport.required(opts, "formula");
        if (counts.equals(covariates)) throw new IOException("Supply the cell counts and sample covariates as distinct tables.");
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        var digest = Map.of(counts, FollowupSupport.hash(counts), covariates, FollowupSupport.hash(covariates));
        manifest.put("input_sha256",Map.of("counts",digest.get(counts),"covariates",digest.get(covariates)));
        manifest.put("engine", "original-sccoda-hmc");
        Path script = work.resolve("workflow.py");
        try (var in = SccodaCli.class.getResourceAsStream(RESOURCE)) {
            if (in == null) throw new IOException("Packaged scCODA workflow is missing. Restore the complete OmicsMatic JAR.");
            Files.copy(in,script);
        }
        manifest.put("workflow_sha256", FollowupSupport.hash(script));
        String home = Path.of(System.getProperty("user.home"), ".local","opt","omicsmatic","sccoda","0.1.9","bin","python").toString();
        String python = FollowupSupport.executable(opts.getOrDefault("python", System.getenv().getOrDefault("SCCODA_PYTHON",home)));
        var command = new ArrayList<>(List.of(python,"-B",script.toString(),"--counts",counts.toString(),
                "--covariates",covariates.toString(),"--formula",formula,"--out",results.toString()));
        for (String key : List.of("reference","reference-absence","draws","burnin","adapt-steps","leapfrog","step-size","fdr","seed")) {
            if (opts.containsKey(key)) { command.add("--"+key); command.add(opts.get(key)); }
        }
        for (String baseline : baselines) { command.add("--baseline"); command.add(baseline); }
        var builder = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("PYTHONNOUSERSITE","1");
        Process process;
        try { process = builder.start(); }
        catch (IOException e) { throw new Unavailable(INSTALL + " " + e.getMessage()); }
        try {
            if (!process.waitFor(timeout, TimeUnit.SECONDS)) throw new IOException("scCODA exceeded --timeout-seconds. Inspect original.log for HMC progress.");
            int exit = process.exitValue();
            if (exit != 0) {
                String detail = lastDiagnostic(log);
                if (exit == 3) throw new Unavailable(INSTALL + " " + detail);
                throw new IOException("scCODA exited " + exit + ". " + detail + " Inspect original.log.");
            }
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt();
            throw new IOException("scCODA interrupted. Inspect original.log.", e);
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly().onExit().join();
            }
        }
        verifyFit(results, manifest, warnings);
        RegenieRuntime.verify(digest);
    }

    private static String lastDiagnostic(Path log) throws IOException {
        String last = "";
        try (var reader = Files.newBufferedReader(log, StandardCharsets.UTF_8)) {
            for (String line; (line = reader.readLine()) != null;) if (!line.isBlank()) last = line.strip();
        }
        return last.substring(0, Math.min(last.length(), 1200));
    }

    static void verifyFit(Path results, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path report = results.resolve("run.json");
        if (!Files.isRegularFile(report) || Files.size(report) > 4_000_000) throw new IOException("Missing or oversized scCODA run.json.");
        var options = new LoaderOptions();
        options.setAllowDuplicateKeys(false);
        options.setMaxAliasesForCollections(0);
        Object parsed;
        try { parsed = new Yaml(new SafeConstructor(options)).load(Files.readString(report)); }
        catch (org.yaml.snakeyaml.error.YAMLException e) { throw new IOException("Malformed scCODA completion record.", e); }
        if (!(parsed instanceof Map<?,?> run) || !(run.get("outputs_sha256") instanceof Map<?,?> hashes)
                || !hashes.keySet().equals(FILES) || !(run.get("warnings") instanceof List<?> notes)
                || notes.stream().anyMatch(note -> !(note instanceof String))
                || !(run.get("sample_count") instanceof Number samples) || samples.intValue() < 1
                || !(run.get("cell_type_count") instanceof Number types) || types.intValue() < 2
                || !(run.get("reference_cell_type") instanceof String reference) || reference.isEmpty()
                || !(run.get("sampling") instanceof Map<?,?> sampling)
                || !Set.of("completed","completed-with-warnings").contains(String.valueOf(run.get("status")))) {
            throw new IOException("Invalid scCODA completion record or incomplete output file list.");
        }
        for (String key : FILES) {
            Path file = results.resolve(key);
            if (!Files.isRegularFile(file) || Files.size(file) == 0 || !FollowupSupport.hash(file).equals(hashes.get(key))) {
                throw new IOException("Incomplete or changed scCODA output: " + key);
            }
        }
        for (Object note : notes) warnings.add("WARNING. " + note);
        if (run.get("inference_status") instanceof String interpretation) manifest.put("inference_status", interpretation);
        manifest.put("run_summary", Map.of("samples", samples, "cell_types", types,
                "reference", reference, "sampling", sampling));
    }

    private static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String message) { super(message); }
    }
}
