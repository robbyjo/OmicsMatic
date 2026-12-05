/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.TimeUnit;

/** Rare-variant set association using the SEAK 0.4.3 score tests. */
final class SeakCli {
    private SeakCli() {}
    static final String COMMIT = "2d49c3977b22ed26587c864967726ab3bb6ba70e";
    static final List<String> HEADER = List.of("set_id","n_samples","n_features","n_condition","trait","kernel",
            "conditioning","statistic","p_value","method","beta","variance","status","message");
    private static final Set<String> OPTIONS = Set.of("out","samples","scores","deeprvat","sets","condition","condition-sets",
            "kinship","trait","kernel","condition-mode","method","phenotype","covariates","timeout-seconds","python");
    private static final String INSTALL = "Install the documented SEAK 0.4.3 CPU runtime and set --python or SEAK_PYTHON. See docs/literature/seak/WORKFLOW.md.";
    private static final String HELP = """
            seak test --samples SAMPLES.tsv (--scores SCORES.tsv | --deeprvat RUN) --out NEW [options]
            seak test-native --samples SAMPLES.tsv (--scores SCORES.tsv | --deeprvat RUN) --out NEW [options]
              [--trait quantitative|binary] [--phenotype phenotype] [--covariates age,sex]
              [--sets SETS.tsv] [--kernel linear|burden] [--method auto|davies|saddle]
              [--condition DOSAGES.tsv] [--condition-mode covariate|g2] [--condition-sets MAP.tsv]
              Original runtime only: [--kinship K.tsv] [--python PYTHON] [--timeout-seconds 86400]

            Start sample and score tables with sample_id. Match individuals by ID. Supply numeric covariates,
            and use 0 and 1 for a binary phenotype. Use NA or NaN for missing phenotypes.
            Each score column is tested singly by default. A set map contains set_id, feature_id and optional
            weight. Linear kernels use the weighted columns jointly. Burden tests use their weighted sum.
            --deeprvat accepts completed original or native DeepRVAT score results.
            Covariate conditioning refits the null model. The separate G2 test is available for quantitative
            phenotypes. A condition map assigns columns to individual sets. Check tests.tsv for unmapped sets.
            Exit 3 identifies an unavailable input or runtime. Exit 2 reports an invalid or unreportable analysis.
            Read WARNINGS.md and the per-set status and message columns before using the p-values.
            """;

    static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String message) { super(message); }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            boolean nativeMode = args[0].equals("test-native");
            if (!nativeMode && !args[0].equals("test")) throw new IOException("Choose test or test-native.");
            String destination = null;
            for (int i = 1; i < args.length; i++) if (args[i].equals("--out")) {
                if (destination != null || ++i == args.length || args[i].isBlank() || args[i].startsWith("--")) throw new IOException("Use one --out NEW.");
                destination = args[i];
            }
            if (destination == null) throw new IOException("Supply --out NEW.");
            int[] exit = {2};
            FollowupSupport.externalTransaction(Map.of("out",destination),"seak-" + args[0], (dir, manifest) -> {
                var warnings = new ArrayList<String>();
                Path work = Files.createTempDirectory(dir,".seak-");
                String status = "failed";
                try {
                    var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), OPTIONS);
                    manifest.put("options",opts);
                    validateOptions(opts, nativeMode);
                    var inputs = new LinkedHashMap<String,Path>();
                    var digests = new LinkedHashMap<Path,String>();
                    for (String key : List.of("samples","scores","sets","condition","condition-sets","kinship")) {
                        if (!opts.containsKey(key)) continue;
                        Path file = Path.of(FollowupSupport.required(opts,key)).toAbsolutePath().normalize();
                        if (!Files.isRegularFile(file) || !Files.isReadable(file)) throw new Unavailable("Restore the readable --" + key + " file at " + file);
                        file = file.toRealPath();
                        inputs.put(key,file);
                        digests.put(file,FollowupSupport.hash(file));
                    }
                    if (opts.containsKey("deeprvat")) {
                        Path root = Path.of(FollowupSupport.required(opts,"deeprvat")).toAbsolutePath().normalize();
                        SeakDeepRvat.bind(root,work,inputs,digests,manifest);
                    }
                    var provenance = new LinkedHashMap<String,String>();
                    digests.forEach((p,h) -> provenance.put(p.toString(),h));
                    manifest.put("input_sha256",provenance);
                    manifest.put("source_version","0.4.3");
                    manifest.put("engine", nativeMode ? "native-java" : "original-seak");
                    Path results = work.resolve("results");
                    if (nativeMode) SeakNativeRun.run(opts,inputs,results);
                    else original(opts,inputs,work,dir.resolve("original.log"),manifest);
                    status = verify(results,manifest,warnings);
                    RegenieRuntime.verify(digests);
                    Files.move(results,dir.resolve("results"));
                    exit[0] = status.equals("unreportable") ? 2 : 0;
                    if (exit[0] == 2) warnings.set(0, "FAIL2. " + warnings.get(0));
                } catch (Unavailable e) {
                    status = "skipped"; exit[0] = 3; warnings.add(0,"SKIP3. " + e.getMessage());
                } catch (IOException | IllegalArgumentException e) {
                    status = "failed"; exit[0] = 2;
                    warnings.add(0,"FAIL2. " + e.getMessage() + " Correct the reported problem and retry in a new output directory.");
                } finally { PredictDbTraining.remove(work); }
                manifest.put("analysis_status",status);
                if (!warnings.isEmpty()) { Files.write(dir.resolve("WARNINGS.md"), warnings); warnings.forEach(err::println); }
            });
            if (exit[0] == 0) out.println("Wrote SEAK set tests to " + Path.of(destination,"results","tests.tsv"));
            return exit[0];
        } catch (Exception e) {
            err.println("SEAK FAIL2. " + e.getMessage() + " Check seak --help and select a new writable output directory.");
            return 2;
        }
    }

    private static void validateOptions(Map<String,String> opts, boolean nativeMode) throws IOException {
        FollowupSupport.required(opts,"samples");
        if (opts.containsKey("scores") == opts.containsKey("deeprvat")) throw new IOException("Supply exactly one of --scores or --deeprvat.");
        String trait = opts.getOrDefault("trait","quantitative");
        String mode = opts.getOrDefault("condition-mode","covariate");
        if (!Set.of("quantitative","binary").contains(trait) || !Set.of("covariate","g2").contains(mode)
                || !Set.of("linear","burden").contains(opts.getOrDefault("kernel","linear"))
                || !Set.of("auto","davies","saddle").contains(opts.getOrDefault("method","auto")))
            throw new IOException("Unknown trait, conditioning, kernel or probability method. Check seak --help.");
        if ((opts.containsKey("condition-mode") || opts.containsKey("condition-sets")) && !opts.containsKey("condition"))
            throw new IOException("Supply --condition when choosing conditioning variables or a conditioning mode.");
        if (trait.equals("binary") && mode.equals("g2")) throw new IOException("SEAK 0.4.3 has no binary G2 implementation. Use --condition-mode covariate for a fixed-covariate conditional test.");
        if (trait.equals("binary") && opts.containsKey("kinship")) throw new IOException("SEAK Scoretest2K requires a quantitative phenotype.");
        if (nativeMode && opts.containsKey("kinship")) throw new Unavailable("Run seak test with the original runtime for the quantitative kinship model.");
        if (nativeMode && (opts.containsKey("python") || opts.containsKey("timeout-seconds"))) throw new IOException("--python and --timeout-seconds apply to seak test.");
    }

    private static void original(Map<String,String> opts, Map<String,Path> inputs, Path work, Path log,
                                 Map<String,Object> manifest) throws IOException {
        Path root = Path.of(System.getProperty("user.home"),".local","opt","omicsmatic");
        Path installed = root.resolve("seak/0.4.3/bin/python");
        Path fallback = root.resolve("deeprvat/1.0.0/bin/python");
        if (!Files.isExecutable(installed) && Files.isExecutable(fallback)) installed = fallback;
        String python = FollowupSupport.executable(opts.getOrDefault("python",System.getenv().getOrDefault("SEAK_PYTHON", installed.toString())));
        int timeout = FollowupSupport.integer(opts,"timeout-seconds",86400,1,Integer.MAX_VALUE);
        Path script = work.resolve("score.py");
        try (var stream = SeakCli.class.getResourceAsStream("/org/jlinalg/omics/seak/score.py")) {
            if (stream == null) throw new IOException("Restore the full OmicsMatic JAR containing the SEAK score workflow.");
            Files.copy(stream,script);
        }
        manifest.put("workflow_sha256",FollowupSupport.hash(script));
        var command = new ArrayList<>(List.of(python,"-B",script.toString(),"--out",work.resolve("results").toString()));
        inputs.forEach((key,file) -> { command.add("--" + key); command.add(file.toString()); });
        for (String key : List.of("trait","kernel","method","condition-mode","phenotype","covariates"))
            if (opts.containsKey(key)) { command.add("--" + key); command.add(opts.get(key)); }
        var builder = new ProcessBuilder(command).directory(work.toFile()).redirectErrorStream(true).redirectOutput(log.toFile());
        builder.environment().put("PYTHONNOUSERSITE","1");
        Process process;
        try { process = builder.start(); } catch (IOException e) { throw new Unavailable(INSTALL + " " + e.getMessage()); }
        try {
            if (!process.waitFor(timeout,TimeUnit.SECONDS)) throw new IOException("SEAK exceeded its timeout. Inspect original.log.");
            int exit = process.exitValue();
            if (exit != 0) {
                String message = "";
                try (var lines = Files.newBufferedReader(log)) {
                    for (String line; (line = lines.readLine()) != null;) if (!line.isBlank()) message = line.strip();
                }
                message = message.substring(0,Math.min(message.length(),1600));
                if (exit == 3) throw new Unavailable(message + " " + INSTALL);
                throw new IOException("SEAK exited " + exit + ". " + message + " Inspect original.log.");
            }
        } catch (InterruptedException e) {
            Thread.currentThread().interrupt(); throw new IOException("SEAK interrupted. Inspect original.log.",e);
        } finally {
            if (process.isAlive()) {
                OwnedProcesses.descendants(process).forEach(ProcessHandle::destroyForcibly);
                process.destroyForcibly().onExit().join();
            }
        }
    }

    static String verify(Path results, Map<String,Object> manifest, List<String> warnings) throws IOException {
        Path report = results.resolve("run.json"), tests = results.resolve("tests.tsv");
        if (!Files.isDirectory(results, LinkOption.NOFOLLOW_LINKS) || !Files.isRegularFile(report, LinkOption.NOFOLLOW_LINKS)
                || !Files.isRegularFile(tests, LinkOption.NOFOLLOW_LINKS)) throw new IOException("Incomplete SEAK result directory.");
        try (var files = Files.list(results)) {
            if (files.count() != 2) throw new IOException("Unexpected file in SEAK results.");
        }
        var r = RegenieRuntime.object(report);
        if (!COMMIT.equals(r.get("source_commit")) || !(r.get("outputs_sha256") instanceof Map<?,?> hashes)
                || !hashes.equals(Map.of("tests.tsv", FollowupSupport.hash(tests))) || !(r.get("warnings") instanceof List<?> notes)
                || notes.stream().anyMatch(s -> !(s instanceof String)))
            throw new IOException("Invalid SEAK completion record or changed tests.tsv.");
        long samples = count(r,"sample_count"), reported = 0, total = 0;
        if (samples == 0 || samples + count(r,"dropped_missing_phenotype") != count(r,"input_sample_count"))
            throw new IOException("Inconsistent SEAK sample counts.");
        var seen = new HashSet<String>();
        try (var reader = Files.newBufferedReader(tests)) {
            if (!String.join("\t",HEADER).equals(reader.readLine())) throw new IOException("Unexpected SEAK result header.");
            for (String line; (line = reader.readLine()) != null;) {
                var row = DelimitedData.parse(line,'\t',total + 2,tests);
                if (row.size() != HEADER.size() || row.get(0).isBlank() || !seen.add(row.get(0))
                        || Long.parseLong(row.get(1)) != samples || Long.parseLong(row.get(2)) < 1 || Long.parseLong(row.get(3)) < 0
                        || !row.get(4).equals(r.get("trait")) || !row.get(5).equals(r.get("kernel")))
                    throw new IOException("Inconsistent SEAK result row " + (total + 2));
                if (row.get(12).equals("reported")) {
                    double p = Double.parseDouble(row.get(8));
                    if (!Double.isFinite(Double.parseDouble(row.get(7))) || !(p >= 0 && p <= 1))
                        throw new IOException("A reported SEAK row has an invalid statistic or p-value.");
                    reported++;
                } else if (!row.get(12).equals("unreportable") || row.get(13).isBlank()) throw new IOException("Missing per-set failure diagnostic.");
                total++;
            }
        } catch (NumberFormatException e) { throw new IOException("Malformed numeric SEAK result.",e); }
        String status = reported == 0 ? "unreportable" : notes.isEmpty() ? "completed" : "completed-with-warnings";
        if (total == 0 || total != count(r,"test_count") || reported != count(r,"reported_count")
                || total - reported != count(r,"unreportable_count") || !status.equals(r.get("status"))
                || (reported < total && notes.isEmpty()) || (reported == 0 && !notes.get(0).toString().startsWith("UNREPORTABLE ANALYSIS")))
            throw new IOException("SEAK summary disagrees with the reported and unreportable rows.");
        for (Object note : notes) warnings.add(note.toString());
        for (String key : List.of("sample_count","input_sample_count","dropped_missing_phenotype","test_count","reported_count","unreportable_count","trait","kernel"))
            manifest.put(key,r.get(key));
        return status;
    }

    private static long count(Map<?,?> record, String key) throws IOException {
        if (record.get(key) instanceof Long n && n >= 0) return n;
        throw new IOException("Invalid SEAK count " + key);
    }
}
