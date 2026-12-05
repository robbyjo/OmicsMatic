/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.TimeUnit;

final class Sce2gOriginalCli {
    private Sce2gOriginalCli() {}
    private static final String HELP = """
            sce2g score-original --features OBSERVED.tsv[.gz] --model multiome|atac --out NEW
              [--python EXE] [--reference DIR] [--id-columns A,B] [--cell-type-column NAME]
              [--epsilon 0.01] [--tpm-threshold NUMBER] [--timeout-seconds 86400]
            Applies the original scE2G v1.3 power-law model to supplied observational feature rows.
            Each cell type must have its entire ranking population. Unspecified grouping ranks all rows together.
            The model TPM threshold defaults to 1 for multiome and 0 for atac.
            Results are in results/scores.tsv.gz. Inspect WARNINGS.md and original.log for diagnostics.
            Missing dependencies or data return SKIP3. Invalid arguments, input and integrity failures return FAIL2.
            See docs/literature/sce2g/ORIGINAL.md for the pinned Python runtime and reference layout.
            """;
    private static final Set<String> ALLOWED = Set.of("features","model","out","reference","python","id-columns",
            "cell-type-column","epsilon","tpm-threshold","timeout-seconds");
    private static final String SETUP = "Run tools/literature/sce2g/setup_original.py as described in docs/literature/sce2g/ORIGINAL.md.";
    private static final class Missing extends IOException {
        private static final long serialVersionUID = 1L;
        Missing(String message) { super(message); }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(args,ALLOWED);
            String destination = FollowupSupport.required(options,"out");
            int[] exit = {0};
            FollowupSupport.externalTransaction(Map.of("out",destination),"sce2g-score-original",(dir,manifest) -> {
                manifest.put("options",options);
                List<String> warnings = new ArrayList<>();
                Path work = Files.createTempDirectory(dir,".sce2g-");
                try {
                    String model = FollowupSupport.required(options,"model");
                    if (!Set.of("multiome","atac").contains(model)) throw new IOException("Select --model multiome or atac.");
                    int timeout = FollowupSupport.integer(options,"timeout-seconds",86400,1,Integer.MAX_VALUE);
                    Path features = Path.of(FollowupSupport.required(options,"features")).toAbsolutePath().normalize();
                    if (!Files.isRegularFile(features) || !Files.isReadable(features)) throw new Missing("Supply a readable --features TSV.");
                    Path prefix = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic","sce2g","1.3.0");
                    Path reference = Path.of(options.getOrDefault("reference",prefix.resolve("source").toString())).toAbsolutePath().normalize();
                    if (!Files.isDirectory(reference)) throw new Missing("Supply the installed --reference directory. " + SETUP);
                    String python = FollowupSupport.executable(options.getOrDefault("python",System.getenv().getOrDefault(
                            "SCE2G_PYTHON",prefix.resolve("bin/python").toString())));
                    String initial = FollowupSupport.hash(features);
                    manifest.put("features_sha256",initial);
                    Path script = work.resolve("score_original.py");
                    try (var stream = Sce2gOriginalCli.class.getResourceAsStream("/org/jlinalg/omics/sce2g/score_original.py")) {
                        if (stream == null) throw new IOException("Missing original scorer bridge. Rebuild the JAR.");
                        Files.copy(stream,script);
                    }
                    manifest.put("bridge_sha256",FollowupSupport.hash(script));
                    var command = new ArrayList<>(List.of(python,"-B",script.toString(),"--model",model,"--reference",reference.toString(),
                            "--features",features.toString(),"--out",work.resolve("results").toString()));
                    for (String key : List.of("id-columns","cell-type-column","epsilon","tpm-threshold"))
                        if (options.containsKey(key)) command.addAll(List.of("--"+key,options.get(key)));
                    runProcess(command,work,dir.resolve("original.log"),timeout);
                    Path results = work.resolve("results");
                    var record = RegenieRuntime.object(results.resolve("run.json"));
                    Path scores = results.resolve("scores.tsv.gz");
                    if (!"1.3".equals(record.get("version")) || !model.equals(record.get("model"))
                            || !(record.get("outputs_sha256") instanceof Map<?,?> hashes)
                            || !hashes.keySet().equals(Set.of("scores.tsv.gz"))
                            || !Files.isRegularFile(scores,LinkOption.NOFOLLOW_LINKS) || Files.size(scores)==0
                            || !FollowupSupport.hash(scores).equals(hashes.get("scores.tsv.gz"))
                            || !(record.get("warnings") instanceof List<?> notes) || notes.stream().anyMatch(n -> !(n instanceof String)))
                        throw new IOException("Incomplete original scE2G result or checksum failure. Inspect original.log.");
                    String state = String.valueOf(record.get("status"));
                    if (!Set.of("completed","completed-with-warnings").contains(state) || state.equals("completed") != notes.isEmpty())
                        throw new IOException("Inconsistent original scE2G result status.");
                    if (!initial.equals(FollowupSupport.hash(features))) throw new IOException("Input features changed during scoring. Retry with a stable copy.");
                    Files.move(results,dir.resolve("results"));
                    notes.forEach(n -> warnings.add((String)n));
                    manifest.put("analysis_status",state);
                } catch (Missing e) {
                    exit[0]=3; manifest.put("analysis_status","skipped"); warnings.add("SKIP3. "+e.getMessage());
                } catch (InterruptedException e) {
                    Thread.currentThread().interrupt();
                    exit[0]=2; manifest.put("analysis_status","failed"); warnings.add("FAIL2. Scoring interrupted. Retry in a new directory.");
                } catch (IOException | IllegalStateException | IllegalArgumentException e) {
                    exit[0]=2; manifest.put("analysis_status","failed"); warnings.add("FAIL2. "+e.getMessage());
                } finally { PredictDbTraining.remove(work); }
                if (!warnings.isEmpty()) { Files.write(dir.resolve("WARNINGS.md"),warnings); warnings.forEach(err::println); }
            });
            if (exit[0]==0) out.println("Wrote original scE2G scores to "+Path.of(destination,"results","scores.tsv.gz"));
            return exit[0];
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+" Check sce2g score-original --help and use a new output directory.");
            return 2;
        }
    }

    private static void runProcess(List<String> command,Path work,Path log,int timeout) throws IOException,InterruptedException {
        var builder = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        Process process;
        try { process=builder.start(); }
        catch (IOException e) { throw new Missing("Unable to start --python. "+SETUP+" "+e.getMessage()); }
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("Timeout. Inspect original.log and retry with a suitable --timeout-seconds.");
            int status=process.exitValue();
            if (status==3) throw new Missing("Original runtime or reference data unavailable. Inspect original.log. "+SETUP);
            if (status!=0) throw new IOException("Original scoring failed. Inspect original.log for the invalid field, reference or runtime condition.");
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly(); process.waitFor();
            }
        }
    }
}
