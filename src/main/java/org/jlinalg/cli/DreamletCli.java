/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.TimeUnit;
import static org.jlinalg.cli.FollowupSupport.*;

final class DreamletCli {
    private DreamletCli() { }

    private static final String HELP = """
            dreamlet --method aggregate|model|fractions --input annotated-cells.rds --out NEW_DIR
              --version 0.99.6|1.1.17|1.4.1 [--assay counts --sample-column sample_id --cluster-column cluster_id]
              model and fractions require --formula '~ condition + (1|donor)'.
              model requires --coefficient NAME. Optional processing thresholds are --min-cells,
              --min-count, --min-samples and --min-prop. Omitted values use the selected upstream version.
            dreamlet --method meta --input study-coefficients.tsv --out NEW_DIR
              Native Java fixed-effect meta-analysis by ID and assay. Required columns: study, ID, assay, logFC, t.
              External methods accept --rscript PATH, --r-library DIR and --timeout-minutes N.
            """;
    private static final Set<String> BASE = Set.of("method","input","out","version","rscript","r-library","timeout-minutes");
    private static final Set<String> GROUPS = Set.of("assay","sample-column","cluster-column");
    private static final Set<String> FIT = Set.of("formula","min-cells","min-count","min-samples","min-prop");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var allowed = new HashSet<>(BASE);
            allowed.addAll(GROUPS);
            allowed.addAll(FIT);
            allowed.add("coefficient");
            var opts = options(args, allowed);
            String method = required(opts, "method");
            String version = method.equals("meta") ? "" : required(opts, "version");
            if (!method.equals("meta") && !Set.of("0.99.6","1.1.17","1.4.1").contains(version)) throw new IOException("Unknown dreamlet version.");
            allowed = new HashSet<>(BASE);
            if (method.equals("meta")) allowed.removeAll(Set.of("rscript","r-library","timeout-minutes","version"));
            else allowed.addAll(GROUPS);
            switch (method) {
                case "model" -> { allowed.add("coefficient"); required(opts, "coefficient"); }
                case "fractions", "meta", "aggregate" -> { }
                default -> throw new IOException("Unknown dreamlet method " + method);
            }
            if (Set.of("model","fractions").contains(method)) { required(opts,"formula"); allowed.addAll(FIT); }
            if (!allowed.containsAll(opts.keySet())) throw new IOException("Incompatible option for " + method);
            int[] status = {0};
            externalTransaction(opts, "dreamlet", (dir, manifest) -> {
                Path work = Files.createDirectory(dir.resolve("work"));
                try {
                    Path input = Path.of(required(opts,"input")).toRealPath();
                    manifest.put("input_sha256",hash(input));
                    Path results = Files.createDirectory(work.resolve("results"));
                    if (method.equals("meta")) DreamletMetaAnalysis.write(input,results.resolve("meta.tsv"));
                    else runR(opts,method,version,input,work,results,dir);
                    rehash(input, manifest.get("input_sha256").toString());
                    Path warnings = results.resolve("warnings.txt");
                    if (Files.exists(warnings)) writeWarning(dir,err,Files.readString(warnings));
                    Files.move(results,dir.resolve("results"));
                    manifest.put("analysis_status",Files.exists(dir.resolve("WARNINGS.md")) ? "completed-with-warnings" : "completed");
                } catch (Exception e) {
                    status[0] = e instanceof RuntimeMissing ? 3 : 2;
                    manifest.put("analysis_status",status[0]==3 ? "skipped" : "failed");
                    writeWarning(dir,err,(status[0]==3 ? "SKIPPED. " : "ERROR. ") + e.getMessage());
                } finally {
                    try (var paths = Files.walk(work)) {
                        for (Path p : paths.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                }
            });
            return status[0];
        } catch (Exception e) { err.println("ERROR. " + e.getMessage()); return 2; }
    }

    private static void runR(Map<String,String> opts,String method,String version,Path input,
                             Path work,Path results,Path dir) throws Exception {
        Path script = work.resolve("dreamlet.R");
        try (var resource = DreamletCli.class.getResourceAsStream("dreamlet.R")) {
            if (resource == null) throw new IOException("The packaged dreamlet R script is missing.");
            Files.copy(resource, script);
        }
        var command = new ArrayList<>(List.of(executable(opts.getOrDefault("rscript","Rscript")), "--vanilla",
                script.toString(),method,version,input.toString(),results.toString()));
        String library = opts.getOrDefault("r-library","");
        command.add(library.isEmpty() ? "" : Path.of(library).toAbsolutePath().normalize().toString());
        for (String key : List.of("assay","sample-column","cluster-column","formula","coefficient",
                "min-cells","min-count","min-samples","min-prop")) command.add(opts.getOrDefault(key,""));
        int timeout = integer(opts,"timeout-minutes",120,1,1440);
        var builder = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true)
                .redirectOutput(dir.resolve("R.log").toFile());
        builder.environment().put("OPENBLAS_NUM_THREADS","1");
        builder.environment().put("OMP_NUM_THREADS","1");
        Process process;
        try { process = builder.start(); }
        catch (IOException e) { throw new RuntimeMissing("Install R and set --rscript to its executable."); }
        try {
            if (!process.waitFor(timeout,TimeUnit.MINUTES)) throw new IOException("R timed out. Inspect R.log and adjust the timeout.");
            if (process.exitValue()==3) throw new RuntimeMissing("Select the R library containing dreamlet " + version + " and its dependencies. See R.log.");
            if (process.exitValue()!=0) throw new IOException("dreamlet failed. Inspect R.log, correct the reported issue and retry in a new output directory.");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly();
                process.waitFor();
            }
        }
        if (!Files.isRegularFile(results.resolve("session.txt"))) throw new IOException("Incomplete dreamlet output. Inspect R.log.");
    }

    private static void rehash(Path path, String expected) throws IOException {
        if (!hash(path).equals(expected)) throw new IOException("Input changed during analysis. Restore it and retry.");
    }

    private static void writeWarning(Path dir, PrintStream err, String message) throws IOException {
        String text = "WARNINGS AND REQUIRED ACTIONS\n\n" + message.strip() + "\n";
        Files.writeString(dir.resolve("WARNINGS.md"),text);
        err.print(text);
    }

    private static final class RuntimeMissing extends IOException {
        private static final long serialVersionUID = 1L;
        RuntimeMissing(String message) { super(message); }
    }
}
