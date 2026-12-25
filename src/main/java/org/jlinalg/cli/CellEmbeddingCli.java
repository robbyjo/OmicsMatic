/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.InputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import java.util.Set;
import static org.jlinalg.cli.FollowupSupport.*;

/** Native/upstream cell representations, retaining skipped/failed attempts and actions. */
final class CellEmbeddingCli {
    private CellEmbeddingCli() { }
    static int run(String[] arguments, PrintStream output, PrintStream error) {
        if (Arrays.asList(arguments).contains("--help")) { output.println(help()); return 0; }
        if (SnfCli.requested(arguments)) return SnfCli.run(arguments, output, error);
        if (LeidenNativeCli.requested(arguments)) return LeidenNativeCli.run(arguments, output, error);
        if (java.util.Collections.indexOfSubList(Arrays.asList(arguments), List.of("--method","umat")) >= 0)
            return UmatCli.run(arguments, output, error);
        if (UmapNative.requested(arguments)) return UmapNative.run(arguments, output, error);
        try {
            Map<String, String> o = options(arguments, Set.of("method", "matrix", "nodes", "graph", "python", "out", "metadata", "batch", "batch-columns", "neighbors", "components", "resolution", "min-dist", "seed", "timeout", "perplexity", "iterations", "learning-rate", "early-exaggeration", "exaggeration-iterations", "min-gradient-norm", "engine", "rscript", "r-library", "theta", "lambda", "sigma", "clusters", "early-stop", "objective", "resolution-sweep", "split-ratio", "metric", "top-mad", "gene-list", "exclude-genes", "gene-annotations"));
            String method = required(o, "method");
            if (!method.equals("tsne") && o.keySet().stream().anyMatch(
                    Set.of("metric","top-mad","gene-list","exclude-genes","gene-annotations")::contains))
                throw new IllegalArgumentException("Use gene selection and metric options with t-SNE, or --metric with native UMAP");
            boolean suppliedGraph = o.containsKey("nodes") || o.containsKey("graph");
            if (suppliedGraph && (!Set.of("leiden", "louvain").contains(method) || o.containsKey("matrix") || o.containsKey("neighbors")))
                throw new IllegalArgumentException("--nodes and --graph require Leiden/Louvain and cannot be combined with --matrix or --neighbors");
            if (o.containsKey("objective") && (!method.equals("leiden") || !Set.of("rb", "cpm").contains(o.get("objective"))))
                throw new IllegalArgumentException("--objective rb or cpm requires Leiden");
            if (o.containsKey("resolution-sweep") || o.containsKey("split-ratio")) {
                if (!suppliedGraph || !"cpm".equals(o.get("objective")) || o.containsKey("resolution")
                        || !o.containsKey("resolution-sweep") || !o.containsKey("split-ratio"))
                    throw new IllegalArgumentException("Use --objective cpm, --nodes, --graph, --resolution-sweep and --split-ratio together, without --resolution");
            }
            if (o.containsKey("engine") && !method.equals("harmony")) throw new IllegalArgumentException("Use --engine java with UMAP, Leiden or Harmony");
            if (method.equals("harmony") && "java".equals(o.get("engine"))) return HarmonyJavaCli.run(o, output, error);
            if (method.equals("harmony") && o.getOrDefault("engine", "python").equals("r")) return HarmonyRCli.run(o, output, error);
            if (o.containsKey("engine") && !o.get("engine").equals("python")) throw new IllegalArgumentException("Harmony engine must be python, r or java");
            if (!method.equals("harmony") && o.keySet().stream().anyMatch(Set.of("theta", "clusters", "batch-columns")::contains)) throw new IllegalArgumentException("Batch correction options require Harmony");
            if (o.keySet().stream().anyMatch(Set.of("rscript", "r-library", "lambda", "sigma", "early-stop")::contains)) throw new IllegalArgumentException("R Harmony options require --method harmony --engine r");
            if (method.equals("tsne")) return TsneEmbeddingCli.run(o, output, error);
            if (!Set.of("umap", "leiden", "louvain", "harmony").contains(method)) throw new IllegalArgumentException("Unknown cell embedding method");
            if (o.keySet().stream().anyMatch(Set.of("perplexity", "learning-rate", "early-exaggeration", "exaggeration-iterations", "min-gradient-norm")::contains))
                throw new IllegalArgumentException("t-SNE optimization options apply only to --method tsne");
            if (o.containsKey("iterations") && !method.equals("harmony")) throw new IllegalArgumentException("--iterations requires t-SNE or Harmony");
            required(o, "python");
            Path input = Path.of(required(o, suppliedGraph ? "nodes" : "matrix")).toAbsolutePath().normalize();
            if (!Files.isRegularFile(input)) throw new IOException("Input does not exist: " + input);
            Path graph = suppliedGraph ? Path.of(required(o, "graph")).toAbsolutePath().normalize() : null;
            if (graph != null && !Files.isRegularFile(graph)) throw new IOException("Graph does not exist: " + graph);
            int timeout = integer(o, "timeout", 3600, 1, 86400);
            if (method.equals("harmony")) {
                required(o, "metadata");
                if (o.containsKey("batch") == o.containsKey("batch-columns"))
                    throw new IllegalArgumentException("Choose one of --batch COLUMN or --batch-columns COLUMN1,COLUMN2");
            } else if (o.containsKey("metadata") || o.containsKey("batch")) throw new IllegalArgumentException("metadata/batch apply only to Harmony");
            if (!method.equals("umap") && (o.containsKey("components") || o.containsKey("min-dist"))
                    || !Set.of("leiden", "louvain").contains(method) && o.containsKey("resolution"))
                throw new IllegalArgumentException("Option does not apply to the requested method");
            final int[] exit = {0};
            transaction(o, "cell-embed-" + method, (directory, manifest) -> {
                Path script = directory.resolve("cell_embedding.py");
                try (InputStream source = CellEmbeddingCli.class.getResourceAsStream("/org/jlinalg/omics/cell_embedding.py")) {
                    if (source == null) throw new IOException("Missing bundled cell adapter");
                    Files.copy(source, script);
                }
                List<String> command = new ArrayList<>(List.of(executable(o.get("python")), "-X", "utf8", "-I", script.toAbsolutePath().toString(),
                    "--method", method, suppliedGraph ? "--nodes" : "--matrix", input.toString()));
                if (graph != null) { command.add("--graph"); command.add(graph.toString()); }
                for (String key : List.of("metadata", "batch", "batch-columns", "theta", "clusters", "iterations", "neighbors", "components", "resolution", "min-dist", "seed", "objective", "resolution-sweep", "split-ratio")) if (o.containsKey(key)) {
                    command.add("--" + key);
                    command.add(key.equals("metadata") ? Path.of(o.get(key)).toAbsolutePath().toString() : o.get(key));
                }
                manifest.put("command", command); manifest.put("adapter_sha256", hash(script));
                if (suppliedGraph) { manifest.put("nodes_sha256", hash(input)); manifest.put("graph_sha256", hash(graph)); }
                String matrixHash = method.equals("harmony") ? hash(input) : null;
                String metadataHash = o.containsKey("metadata") ? hash(Path.of(o.get("metadata"))) : null;
                if (metadataHash != null) manifest.put("metadata_sha256", metadataHash);
                Path python = Path.of(o.get("python"));
                if (Files.isRegularFile(python)) manifest.put("python_executable_sha256", hash(python));
                String processFailure = null;
                try { process(command, directory, timeout); }
                catch (IOException failure) { processFailure = failure.getMessage(); }
                Path statusFile = directory.resolve("analysis-status.json");
                if (!Files.isRegularFile(statusFile)) {
                    boolean unavailable = method.equals("harmony") && processFailure != null && processFailure.startsWith("Cannot run program");
                    manifest.put("analysis_status", unavailable ? "skipped-dependency-unavailable" : "failed"); manifest.put("error", processFailure == null ? "Adapter omitted status protocol" : processFailure);
                    Files.writeString(directory.resolve("WARNINGS.md"), (unavailable ? "# SKIPPED ANALYSIS\n\n" : "# ANALYSIS FAILED\n\n") + manifest.get("error")
                        + "\n\nRequired action: supply a working Python and the pinned optional packages; inspect external.log and rerun to a new output directory. No successful analysis is published.\n");
                    exit[0] = unavailable ? 3 : 2;
                    writeDependencyStatus(directory, unavailable);
                    return;
                }
                Object parsed = SimpleJson.parse(Files.readString(statusFile));
                if (!(parsed instanceof Map<?, ?> status)) throw new IOException("Invalid adapter status protocol");
                String state = String.valueOf(status.get("status"));
                manifest.put("analysis_status", state); manifest.put("analysis_detail", status.get("detail"));
                manifest.put("required_action", status.get("required_action"));
                if (state.equals("completed") && processFailure == null) {
                    try {
                        DelimitedData matrix = DelimitedData.read(input), results = DelimitedData.read(directory.resolve("results.tsv"));
                        if (suppliedGraph && (!hash(input).equals(manifest.get("nodes_sha256")) || !hash(graph).equals(manifest.get("graph_sha256"))))
                            throw new IOException("Supplied graph files changed during analysis");
                        if (method.equals("harmony") && (!matrix.header().equals(results.header()) || !matrixHash.equals(hash(input))
                                || !metadataHash.equals(hash(Path.of(o.get("metadata"))))))
                            throw new IOException("Harmony input hashes or output component identities changed");
                        if (!results.header().get(0).equals("obs_id") || !results.rows().stream().map(r -> r[0]).toList().equals(matrix.rows().stream().map(r -> r[0]).toList()))
                            throw new IOException("Adapter changed observation identities/order");
                        for (String[] row : results.rows()) for (int i = 1; i < row.length; i++) finite(row[i], "adapter output");
                        if (!Files.isRegularFile(directory.resolve("session.json"))) throw new IOException("Adapter omitted dependency versions");
                    } catch (IOException | RuntimeException failure) {
                        exit[0] = 2; manifest.put("analysis_status", "failed-output-validation");
                        manifest.put("error", failure.getMessage());
                        Files.deleteIfExists(directory.resolve("results.tsv"));
                        Files.writeString(directory.resolve("WARNINGS.md"), "# ANALYSIS FAILED\n\nUpstream output validation failed: " + failure.getMessage()
                            + "\n\nRequired action: inspect external.log and the pinned upstream package versions, correct the adapter/input mismatch and rerun to a new output directory. No successful analysis result is published.\n");
                    }
                } else {
                    exit[0] = state.startsWith("skipped") ? 3 : 2;
                    Files.deleteIfExists(directory.resolve("results.tsv"));
                    if (processFailure != null) manifest.put("process_error", processFailure);
                    if (!Files.exists(directory.resolve("WARNINGS.md"))) Files.writeString(directory.resolve("WARNINGS.md"),
                        "# " + state.toUpperCase(java.util.Locale.ROOT) + "\n\n" + status.get("detail") + "\n\nRequired action: " + status.get("required_action") + "\n");
                }
            });
            if (exit[0] == 0) output.println("Cell representation completed: " + o.get("out"));
            else error.println((exit[0] == 3 ? "SKIPPED ANALYSIS" : "ANALYSIS FAILED") + ": see " + Path.of(o.get("out")).resolve("WARNINGS.md") + " for the error and required action.");
            return exit[0];
        } catch (Exception failure) { error.println("jlinalg: " + failure.getMessage()); return 2; }
    }
    private static void writeDependencyStatus(Path directory, boolean unavailable) throws IOException {
        String state = unavailable ? "skipped-dependency-unavailable" : "failed";
        Files.writeString(directory.resolve("analysis-status.json"), "{\"status\":\"" + state + "\",\"detail\":\"See WARNINGS.md\"}\n");
    }

    static String help() { return """
        cell-embed --method tsne|umap|leiden|louvain|harmony --matrix pca.tsv --out NEW_DIR
        Matrix: obs_id, then supplied PCA component columns. Exact IDs and finite values required.
        t-SNE: native Java, no --python. [--perplexity 30 --iterations 1000 --seed 1
          --learning-rate 50 --early-exaggeration 12 --exaggeration-iterations 250 --min-gradient-norm 1e-7]
          --metric euclidean (default), spearman (1-rho) or spearman-chord (sqrt(2-2*rho)).
          Spearman ranks within each observation. Input obs_id and feature columns by default.
          For gene_id rows and sample columns use --top-mad N [--exclude-genes FILE] or --gene-list FILE.
          Use --gene-annotations gene_name,gene_biotype to skip named fields just after gene_id.
          Both lists use one gene_id column. See docs/literature/tsne-spearman.md.
          Exact 2D optimization: 3..2000 observations, <=200 million feature comparisons
          (N*N*features for Euclidean, distinct pairs times features for Spearman).
          Perplexity must be >1 and <=N-1, and attainable given tied nearest distances.
          Default early updates: min(250, iterations/4). diagnostics.tsv and session.yaml record KL and stopping.
        Native Leiden: --method leiden --engine java --nodes NODES --graph GRAPH
          Or supply --matrix PCS.tsv [--neighbors 15] to build a Gaussian-weighted union graph.
          [--objective rb|cpm --resolution 1 --iterations 2 --seed 1 --beta 0.01]
          Use --iterations -1 for stability. For a warm CPM sweep on a supplied graph,
          replace --resolution with --resolution-sweep 0.001,0.01,0.1 --split-ratio 20.
          Read results.tsv, quality.tsv and graph.tsv. See docs/literature/scanpy-leiden.md.
        Upstream methods below require --python PYTHON:
        UMAP (default Python adapter): [--neighbors 15 --components 2 --min-dist 0.1 --seed 1]
        Ordered-stage embedding: --method umat --engine java --stages LABELS --stage-order ORDER --out NEW
          --matrix PCS [--pcs N | --variance-ratios TABLE] or --nodes IDS --pair-knn MANIFEST
          [--neighbors 100 --solver bisection|newton --graph-only true --seed 123456 --min-dist 0.5]
          Refit each adjacent pair. Later pairs replace earlier within-stage edges. See docs/literature/umat.md.
        Native UMAP requires no Python. Use cell-embed --method umap --engine java --out NEW
          --matrix TSV [--metric euclidean|cosine|precomputed --neighbors 15
          --local-connectivity 1 --set-op-mix-ratio 1] or --nodes TSV --graph TSV_OR_MTX.
          Or --knn neighbors.tsv --knn-mode uwot|umap-learn [--local-connectivity 1
          --set-op-mix-ratio 1]. Group cell,rank,neighbor,distance by cell with ranks 1..k
          excluding self. Use uwot for Seurat WNN list input or umap-learn to add a self slot.
          For euclidean (default) or cosine, supply obs_id or cell and finite feature columns.
          For --metric precomputed, use obs_id or cell followed by observation IDs in row order.
          Give square, symmetric, nonnegative finite distances with a zero diagonal, up to
          16 million cells. Self counts as one neighbor. Remaining ties use input order.
          Nodes use obs_id or BBKNN cell,batch. Supply unique undirected source,target,weight edges
          or symmetric Matrix Market data. Results retain node order, with NA for isolates.
          [--components 2|3 --min-dist 0.1 --spread 1 --seed 1 --init spectral|random|supplied
           --initial TSV (obs_id,UMAP1,UMAP2[,UMAP3] for supplied) --epochs 500 (200 above 10000)
           --learning-rate 1 --negative-sample-rate 5 --repulsion-strength 1].
          To project new rows use --matrix REF --reference-embedding MAP --query QUERY
          or --reference-embedding MAP --query-knn RANKS. For projection use --transform-seed 42
          and match the reference settings. --epochs is the training count, if supplied.
          SKIP3 restore missing inputs. FAIL2 check dimensions, IDs and options. Retry in a new directory.
          See docs/literature/umap-native.md and docs/literature/umap-project.md.
        Leiden/Louvain: [--neighbors 15 --resolution 1 --seed 1]; weighted undirected union kNN graph.
          Or replace --matrix with --nodes nodes.tsv --graph edges.tsv (no --neighbors).
          Nodes: one obs_id column, all nodes including isolates. Edges: source,target,weight TSV;
          positive finite weights, undirected, no self-loops or duplicate/reversed edges.
          At least one edge; <=100000 nodes, <=1000000 edges, <=128 MiB per input table.
          Leiden objective: --objective rb (default) or cpm (Constant Potts Model).
          On supplied graphs use --objective cpm --resolution-sweep 0.001,0.01,0.1 --split-ratio 20
          to warm-start successive resolutions until size(cluster 0)/size(cluster 1) is strictly below the cutoff.
          Sweep history records each tried membership. If no split qualifies, exit 2 and inspect WARNINGS.md.
          Supplied weights are used directly; graph.tsv records canonical node-order edges.
        Harmony: --metadata cells.tsv --batch COLUMN; >=2 batches, same obs_id universe.
          Python harmonypy 2.1.0 accepts --batch COLUMN or --batch-columns COLUMN1,COLUMN2
          [--theta WEIGHT_OR_COMMA_LIST --iterations MAX --clusters K]. Output preserves both axes.
          Explicit --engine java fits the harmonypy 0.0.10 algorithm on supplied PCs, without Python.
          Use --batch COLUMN or --batch-columns X,Y. Each needs at least two categories.
          [--seed 0 --theta 1 --lambda 1 --sigma 0.1 --iterations 10 --clusters K]
          theta and lambda accept one value or one per column. Review objective.tsv and WARNINGS.md.
          Limits and version differences are in docs/literature/harmony-fit.md.
          Explicit --engine r uses R harmony 2.0.5:
          --rscript RSCRIPT --r-library PRIVATE_R_LIBRARY (no --python)
          [--theta 2 --lambda 1 --sigma 0.1 --clusters AUTO --iterations 10 --early-stop true --seed 1]
          Default R clusters=min(100,max(2,round(N/30))); ncores=1; fixed positive lambda.
          R limits: 4..100000 observations, <=256 components, N*components <=5 million,
          N*clusters <=10 million, <=128 MiB per table. R settings/session and batch centroids retained.
        Upstream: [--timeout 3600]. Pinned versions and full scope are recorded in session.json.
        Install only in an allowed environment: python tools/literature/install_cell_dependencies.py --allow-install
        Then supply build/omics-cell-tools-env/Scripts/python.exe (Windows) or bin/python (POSIX).
        Missing/incompatible dependencies skip the analysis, preserve WARNINGS.md and return status 3.
        Other failures preserve diagnostics and return 2. A skipped attempt has no successful results.tsv.
        Exact graph construction is bounded to 200 million distance work units; UMAP <=100000 observations.
        These are exploratory representations, not population-level inference or automatic cell annotation.
        """ + SnfCli.HELP; }
}
