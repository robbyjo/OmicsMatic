/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Runs the selected Pegasus release and publishes only validated outputs. */
final class PegasusCli {
    private PegasusCli() {}
    private static final Set<String> QC = Set.of("min-genes","max-genes","min-umis","max-umis","mito-prefix","percent-mito");
    private static final String HELP = """
            pegasus OPERATION --input FILE.h5ad --out NEW [--python EXEC] [--expected-version VERSION] [--timeout SECONDS]
              qc-original         [--min-genes N --max-genes N --min-umis N --max-umis N]
                                  [--mito-prefix MT- --percent-mito P --select-singlets true|false --filter true|false]
              normalize-original  [--percent-cells P --norm-count TOTAL]
              pca-original        [--components N --features FIELD|all --threads N --seed N]
              signature-original  --signature cell_cycle_human|mitochondrial_genes_human|ribosomal_genes_human [--bins N --seed N]
              doublets-original   [--channel-attr FIELD --clust-attr FIELD --min-cells N --components N]
                                  [--threads N --seed N --expected-rate FRACTION --mark true|false]
              atlas-original       [--components N --features FIELD|all | --feature-list NAMES] [--neighbors K --threads N --seed N]
              r045-original       --hvf-mode published|channel [--threads N --seed N]
              cluster-original    --method leiden|louvain [--resolution R --components N --neighbors K]
                                  [--no-hvf true|false --top-features N --threads N --seed N]
                                  [--min-genes N --max-genes N --min-umis N --max-umis N --mito-prefix MT- --percent-mito P]
            Supply one H5AD containing the RNA modality. QC and normalization use counts.
            PCA and signatures use normalized values. Atlas requires Source, n_counts, percent_mito,
            cycle_diff and a selected feature mask. Cluster uses the upstream 1.5.0 pipeline for
            one sample. Result files are data.h5ad, summary.json and runtime.log. Read WARNINGS.md
            for missing prerequisites (exit 3), execution failures (exit 2), or upstream warnings.
            """ + PegasusLogNorm.HELP;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("log-norm"))
            return PegasusLogNorm.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            return 0;
        }
        String op = args[0];
        var allowed = new HashSet<>(Set.of("input","out","python","expected-version","timeout"));
        switch (op) {
            case "qc-original" -> { allowed.addAll(QC); allowed.addAll(Set.of("filter","select-singlets")); }
            case "normalize-original" -> allowed.addAll(Set.of("percent-cells","norm-count"));
            case "pca-original", "atlas-original" -> {
                allowed.addAll(Set.of("features","components","threads","seed"));
                if (op.equals("atlas-original")) allowed.addAll(Set.of("neighbors","feature-list"));
            }
            case "r045-original" -> allowed.addAll(Set.of("hvf-mode","threads","seed"));
            case "doublets-original" -> allowed.addAll(Set.of("channel-attr","clust-attr","min-cells","components","threads","seed","expected-rate","mark"));
            case "signature-original" -> allowed.addAll(Set.of("signature","bins","seed"));
            case "cluster-original" -> {
                allowed.addAll(QC);
                allowed.addAll(Set.of("method","resolution","components","neighbors","no-hvf","top-features","threads","seed"));
            }
            default -> { err.println("FAIL2. Unknown Pegasus operation. See pegasus --help."); return 2; }
        }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), allowed);
            return VariantScoreAnalysis.execute("Pegasus", op, opts, out, err, (dir, manifest, warnings) ->
                    execute(op, opts, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See pegasus --help.");
            return 2;
        }
    }

    private static void execute(String op, Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        var request = new LinkedHashMap<String,Object>();
        for (String key : List.of("min-genes","min-umis","max-genes","max-umis","components","neighbors","top-features","threads","seed","bins","min-cells"))
            if (opts.containsKey(key)) {
                int minimum = Set.of("min-genes","min-umis","seed").contains(key) ? 0 : key.equals("neighbors") ? 2 : 1;
                request.put(key, FollowupSupport.integer(opts,key,minimum,minimum,Integer.MAX_VALUE));
            }
        for (String key : List.of("percent-mito","percent-cells","norm-count","resolution","expected-rate")) {
            if (!opts.containsKey(key)) continue;
            double number = FollowupSupport.finite(opts.get(key),key);
            boolean percent = key.startsWith("percent-");
            if (percent ? number < 0 || number > 100 : number <= 0)
                throw new IOException("--" + key + (percent ? " must be between 0 and 100" : " must be positive"));
            if (key.equals("expected-rate") && number >= 1) throw new IOException("--expected-rate must be between 0 and 1, exclusive");
            request.put(key,number);
        }
        for (String key : List.of("filter","no-hvf","mark","select-singlets")) {
            if (!opts.containsKey(key)) continue;
            String value = opts.get(key);
            if (!Set.of("true","false").contains(value)) throw new IOException("--" + key + " requires true or false");
            request.put(key,Boolean.parseBoolean(value));
        }
        if (op.equals("cluster-original") && !Set.of("leiden","louvain").contains(opts.getOrDefault("method","")))
            throw new IOException("Supply --method leiden or --method louvain for single-sample clustering");
        if (op.equals("r045-original") && !Set.of("published","channel").contains(opts.getOrDefault("hvf-mode","")))
            throw new IOException("Supply --hvf-mode published or explicitly request the channel adaptation");
        if (op.equals("signature-original") && !Set.of("cell_cycle_human","mitochondrial_genes_human","ribosomal_genes_human").contains(opts.getOrDefault("signature","")))
            throw new IOException("Choose a human cell-cycle, mitochondrial or ribosomal --signature from pegasus --help");
        if (Boolean.TRUE.equals(request.get("no-hvf")) && request.containsKey("top-features"))
            throw new IOException("Omit --top-features when --no-hvf is true");
        for (String key : List.of("mito-prefix","features","signature","method","hvf-mode","channel-attr","clust-attr"))
            if (opts.containsKey(key)) request.put(key,FollowupSupport.required(opts,key));
        String version = opts.getOrDefault("expected-version", switch (op) {
            case "signature-original" -> "1.8.1";
            case "atlas-original" -> "1.10.1";
            case "cluster-original", "r045-original" -> "1.5.0";
            default -> "1.7.0";
        });
        if (Set.of("cluster-original","r045-original").contains(op) && !version.equals("1.5.0"))
            throw new IOException("The single-sample cluster pipeline requires --expected-version 1.5.0");
        int seconds = FollowupSupport.integer(opts, "timeout", 3600, 1, Integer.MAX_VALUE);
        var input = AnalysisFileSupport.input(opts,"input");
        if (!input.path().getFileName().toString().toLowerCase(java.util.Locale.ROOT).endsWith(".h5ad"))
            throw new IOException("Supply a single RNA H5AD file using --input FILE.h5ad");
        AnalysisFileSupport.Pin features = null;
        if (opts.containsKey("feature-list")) {
            if (opts.containsKey("features")) throw new IOException("Choose --feature-list or --features");
            features = AnalysisFileSupport.input(opts, "feature-list");
            request.put("feature-list",features.path().toString());
        }
        request.put("operation",op);
        request.put("input",input.path().toString());
        request.put("expected-version",version);
        Path job = dir.resolve("request.json"), worker = dir.resolve("worker.py"), log = dir.resolve("runtime.log");
        try (var stream = PegasusCli.class.getResourceAsStream("/org/jlinalg/pegasus/worker.py")) {
            if (stream == null) throw new IOException("Restore the complete JAR containing the Pegasus worker");
            Files.copy(stream,worker);
        }
        try {
            Files.writeString(job,new Gson().toJson(request));
            var command = List.of(FollowupSupport.executable(opts.getOrDefault("python","python")), "-B",
                    worker.toAbsolutePath().toString(), job.toAbsolutePath().toString());
            int code = AnalysisFileSupport.process(command, log, dir, seconds);
            if (code != 0) {
                String detail = AnalysisFileSupport.diagnostic(log);
                if (code == 3)
                    throw new VariantScoreAnalysis.Unavailable(detail + ". Supply --python from a compatible pegasuspy environment");
                throw new IOException("Pegasus exited " + code + ". " + detail);
            }
        } finally {
            Files.deleteIfExists(worker);
            Files.deleteIfExists(job);
        }
        input.check();
        if (features != null) { features.check(); manifest.put("feature_list_sha256",features.sha256()); }
        try (var reader = Files.newBufferedReader(dir.resolve("summary.json"))) {
            var report = JsonParser.parseReader(reader).getAsJsonObject();
            if (!report.get("operation").getAsString().equals(op) || !report.get("pegasus_version").getAsString().equals(version)
                    || !report.get("readback_verified").getAsBoolean() || !Files.isRegularFile(dir.resolve("data.h5ad"))
                    || Files.size(dir.resolve("data.h5ad"))==0)
                throw new IOException("The Pegasus output or readback receipt disagrees with the requested operation");
            report.getAsJsonArray("warnings").forEach(w -> warnings.add(w.getAsString()));
        }
        manifest.put("input_sha256", input.sha256());
        manifest.put("output_sha256", FollowupSupport.hash(dir.resolve("data.h5ad")));
        manifest.put("pegasus_version",version);
    }
}
