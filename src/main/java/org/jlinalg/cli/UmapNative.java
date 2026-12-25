/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.embedding.UmapFuzzy;
import org.jlinalg.embedding.UmapLayout;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class UmapNative {
    private UmapNative() {}

    static boolean requested(String[] args) {
        var list = Arrays.asList(args);
        return Collections.indexOfSubList(list, List.of("--method","umap")) >= 0
                && Collections.indexOfSubList(list, List.of("--engine","java")) >= 0;
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            String[] local = Arrays.stream(args).filter(s -> !s.equals("--no-log") && !s.equals("--no-config"))
                    .toArray(String[]::new);
            var o = options(local, Set.of("method","engine","matrix","nodes","graph","knn","knn-mode","components",
                    "neighbors","metric","init","initial","epochs","seed","out","min-dist","spread",
                    "negative-sample-rate","repulsion-strength","learning-rate","local-connectivity",
                    "set-op-mix-ratio","query","reference-embedding","transform-seed","query-knn"));
            return VariantScoreAnalysis.execute("cell-embed","umap",o,out,err,(dir,manifest,warnings) -> {
                try {
                    embed(o,dir,manifest,warnings);
                } catch (VariantScoreAnalysis.Unavailable | java.nio.file.NoSuchFileException ex) {
                    warnings.add("SKIPPED. Required action is to restore the missing local UMAP input and retry.");
                    throw ex;
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check cell-embed --help.");
            return 2;
        }
    }

    private static void embed(Map<String,String> o, Path dir, Map<String,Object> manifest,
                              List<String> warnings) throws IOException {
        if (o.containsKey("query") || o.containsKey("reference-embedding") || o.containsKey("transform-seed")
                || o.containsKey("query-knn")) {
            UmapProject.run(o,dir,manifest,warnings);
            return;
        }
        boolean matrix = o.containsKey("matrix");
        boolean ranked = o.containsKey("knn");
        boolean suppliedGraph = o.containsKey("nodes") || o.containsKey("graph");
        if ((matrix ? 1 : 0) + (ranked ? 1 : 0) + (suppliedGraph ? 1 : 0) != 1
                || o.containsKey("nodes") != o.containsKey("graph"))
            throw new IllegalArgumentException("Supply --matrix, --knn, or both --nodes and --graph");
        if (ranked != o.containsKey("knn-mode") ||
                ranked && !Set.of("umap-learn","uwot").contains(o.get("knn-mode")))
            throw new IllegalArgumentException("Use --knn with --knn-mode uwot or umap-learn");
        if (!matrix && (o.containsKey("neighbors") || o.containsKey("metric")))
            throw new IllegalArgumentException("Neighbor search parameters apply only to --matrix");
        if (suppliedGraph && (o.containsKey("local-connectivity") || o.containsKey("set-op-mix-ratio")))
            throw new IllegalArgumentException("Smoothing requires --matrix or --knn");
        String init = o.getOrDefault("init","spectral");
        if (init.equals("supplied") != o.containsKey("initial"))
            throw new IllegalArgumentException("Use --init supplied and --initial together");
        int d = integer(o,"components",2,2,3);
        long seed = Long.parseLong(o.getOrDefault("seed","1"));
        var curve = UmapLayout.curve(number(o,"min-dist",0.1),number(o,"spread",1));
        var pins = new TreeMap<String,Impute5Original.Pin>();
        for (String key : List.of("matrix","nodes","graph","knn","initial")) if (o.containsKey(key)) {
            var input = PhmTables.input(o,key);
            pins.put(key,input);
            manifest.put(key + "_sha256",input.sha256());
        }
        List<String> ids;
        UmapTables.Edges graph;
        UmapFuzzy.Graph fitted = null;
        if (ranked) {
            var x = UmapTables.ranked(pins.get("knn").path());
            ids = x.ids();
            String mode = o.get("knn-mode");
            int k = x.indices()[0].length;
            var g = UmapFuzzy.fromNeighbors(x.indices(),x.distances(),mode,
                    number(o,"local-connectivity",1), number(o,"set-op-mix-ratio",1));
            fitted = g.graph();
            manifest.put("knn_mode",mode);
            manifest.put("nonself_neighbors",k);
            manifest.put("effective_neighbors",mode.equals("uwot") ? k : k+1);
            if (mode.equals("uwot")) {
                manifest.put("bandwidth_fallbacks",g.bandwidthFallbacks());
                if (g.bandwidthFallbacks() > 0)
                    warnings.add("WARNING. Bandwidth search did not converge for " + g.bandwidthFallbacks()
                            + " cells. Used the best tested bandwidth as in uwot. Check ties, distance scale and local connectivity.");
            }
        } else if (matrix) {
            String metric = o.getOrDefault("metric","euclidean");
            boolean precomputed = metric.equals("precomputed");
            var x = UmapTables.matrix(pins.get("matrix").path(), precomputed);
            ids = x.ids();
            int n = ids.size();
            if (n < 3) throw new IllegalArgumentException("Supply at least three observations");
            if (!precomputed && (long)n*(n-1)/2 > 200_000_000L/x.data()[0].length)
                throw new IllegalArgumentException("Exact distance search exceeds 200 million feature comparisons. Supply --nodes and --graph");
            int k = integer(o,"neighbors",15,2,Integer.MAX_VALUE);
            if (k >= n) {
                k = n-1;
                warnings.add("WARNING. Reduced --neighbors to " + k + " for " + n + " observations.");
            }
            if ((long)n*k > 10_000_000L)
                throw new IllegalArgumentException("Reduce --neighbors to fit 10 million neighbor slots or supply a graph");
            fitted = UmapFuzzy.build(x.data(), k, metric, number(o,"local-connectivity",1), number(o,"set-op-mix-ratio",1));
            manifest.put("effective_neighbors",k);
            manifest.put("metric",metric);
            if (precomputed) manifest.put("distance_cells",(long)n*n);
        } else {
            ids = UmapTables.nodes(pins.get("nodes").path());
            if (ids.size() > 100_000) throw new IllegalArgumentException("Graph mode accepts at most 100000 nodes");
        }
        if (fitted != null) {
            manifest.put("local_connectivity",number(o,"local-connectivity",1));
            manifest.put("set_op_mix_ratio",number(o,"set-op-mix-ratio",1));
            graph = new UmapTables.Edges(fitted.offsets(),fitted.columns(),fitted.weights());
            try (var t = output(dir,"bandwidths.tsv","obs_id","sigma","rho")) {
                for (int i = 0; i < ids.size(); i++) t.printRecord(ids.get(i),fitted.sigmas()[i],fitted.rhos()[i]);
            }
        } else {
            graph = UmapTables.graph(pins.get("graph").path(),ids);
        }
        layout(o,dir,manifest,warnings,ids,graph,d,seed,init,curve,
                pins.containsKey("initial") ? pins.get("initial").path() : null, false);
        for (var pin : pins.values()) pin.check();
    }

    static void layout(Map<String,String> o, Path dir, Map<String,Object> manifest, List<String> warnings,
                       List<String> ids, UmapTables.Edges graph, int d, long seed, String init,
                       UmapLayout.Curve curve, Path initial, boolean graphOnly) throws IOException {
        try (var t = output(dir,"graph.tsv","source","target","weight")) {
            for (int i = 0; i < ids.size(); i++) {
                for (int p = graph.offsets()[i]; p < graph.offsets()[i+1]; p++) {
                    int j = graph.columns()[p];
                    if (j > i) t.printRecord(ids.get(i),ids.get(j),graph.weights()[p]);
                }
            }
        }
        try (var t = output(dir,"nodes.tsv","obs_id")) {
            for (String id : ids) t.printRecord(id);
        }
        manifest.put("engine","java");
        manifest.put("observations",ids.size());
        manifest.put("edges",graph.weights().length/2);
        if (graphOnly) return;
        int epochs = integer(o,"epochs",UmapLayout.defaultEpochs(ids.size()),2,1_000_000);
        var opts = new UmapLayout.Options(d,epochs,seed,init,curve,number(o,"learning-rate",1),
                integer(o,"negative-sample-rate",5,1,10000),number(o,"repulsion-strength",1));
        double[][] supplied = initial == null ? null : UmapTables.initial(initial,ids,d);
        var result = UmapLayout.fit(graph.offsets(),graph.columns(),graph.weights(),opts,supplied);
        positions(dir,"initial.tsv",ids,result.initial(),d);
        int isolates = positions(dir,"results.tsv",ids,result.coordinates(),d);
        if (isolates != 0) warnings.add("WARNING. " + isolates + " isolated observations have NA coordinates. "
                + "Check graph connectivity and weights, or increase --epochs to retain weak edges.");
        manifest.put("dimensions",d);
        manifest.put("isolates",isolates);
        manifest.put("retained_edges",result.retainedEdges());
        manifest.put("epochs",epochs);
        manifest.put("init",init);
        manifest.put("seed",seed);
        manifest.put("curve_a",curve.a());
        manifest.put("curve_b",curve.b());
        manifest.put("learning_rate",opts.learningRate());
        manifest.put("negative_sample_rate",opts.negativeSampleRate());
        manifest.put("repulsion_strength",opts.repulsion());
    }

    static int positions(Path dir, String file, List<String> ids, double[][] x, int d) throws IOException {
        String[] header = d == 2 ? new String[]{"obs_id","UMAP1","UMAP2"} : new String[]{"obs_id","UMAP1","UMAP2","UMAP3"};
        int missing = 0;
        try (var t = output(dir,file,header)) {
            Object[] row = new Object[d+1];
            for (int i = 0; i < ids.size(); i++) {
                row[0] = ids.get(i);
                if (Double.isNaN(x[i][0])) missing++;
                for (int j = 0; j < d; j++) row[j+1] = Double.isNaN(x[i][j]) ? "NA" : x[i][j];
                t.printRecord(row);
            }
        }
        return missing;
    }
}
