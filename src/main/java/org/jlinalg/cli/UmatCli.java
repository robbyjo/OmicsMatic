/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.embedding.UmapLayout;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.*;

/** UMAT on a supplied PCA representation or the ranks from each adjacent-stage search. */
final class UmatCli {
    private UmatCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        try {
            String[] local = Arrays.stream(args).filter(s -> !s.equals("--no-log") && !s.equals("--no-config"))
                    .toArray(String[]::new);
            var o = options(local, Set.of("method","engine","stages","stage-order","neighbors","matrix",
                    "pcs","variance-ratios","variance-precision","nodes","pair-knn","solver","graph-only",
                    "init","initial","epochs","seed","min-dist","out"));
            return VariantScoreAnalysis.execute("cell-embed","umat",o,out,err,
                    (dir,meta,warnings) -> fit(o,dir,meta,warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See cell-embed --help.");
            return 2;
        }
    }

    private static void fit(Map<String,String> o, Path dir, Map<String,Object> meta,
                            List<String> warnings) throws IOException {
        if (!"java".equals(o.get("engine"))) throw new IOException("UMAT requires --engine java");
        boolean ranked = o.containsKey("pair-knn"), half = o.containsKey("variance-ratios");
        if (ranked != o.containsKey("nodes") || ranked == o.containsKey("matrix"))
            throw new IOException("Choose --matrix or both --nodes and --pair-knn");
        if (ranked && (half || o.containsKey("pcs")) || half && o.containsKey("pcs")
                || !half && o.containsKey("variance-precision"))
            throw new IOException("For a PC matrix choose --pcs or --variance-ratios with optional --variance-precision");
        String solver = o.getOrDefault("solver","bisection");
        if (!Set.of("bisection","newton").contains(solver)) throw new IOException("Use --solver bisection or newton");
        int neighbors = integer(o,"neighbors",100,2,Integer.MAX_VALUE);
        boolean only = bool(o,"graph-only",false);
        if (only && List.of("init","initial","seed","epochs","min-dist").stream().anyMatch(o::containsKey))
            throw new IOException("Omit layout options when using --graph-only true");
        String init = o.getOrDefault("init","spectral");
        if (init.equals("supplied") != o.containsKey("initial")) throw new IOException("Use --init supplied and --initial together");
        long seed = Long.parseLong(o.getOrDefault("seed","123456"));
        double minDist = number(o,"min-dist",.5);
        var curve = UmapLayout.curve(minDist,1);
        var pins = new TreeMap<String,Pin>();
        for (String key : List.of("matrix","nodes","pair-knn","variance-ratios","initial","stages","stage-order"))
            if (o.containsKey(key) || key.equals("stage-order") || key.equals("stages")) {
                Pin pin = input(o,key);
                pins.put(key,pin);
                meta.put(key.replace('-','_') + "_sha256",pin.sha256());
            }

        List<String> ids;
        double[][] data = null;
        if (ranked) {
            ids = UmapTables.nodes(pins.get("nodes").path());
        } else {
            var matrix = UmapTables.matrix(pins.get("matrix").path());
            ids = matrix.ids();
            data = matrix.data();
            int width = matrix.columns().size();
            int selected = integer(o,"pcs",width,1,width);
            if (half) {
                String precision = o.getOrDefault("variance-precision","float64");
                selected = UmatInputs.half(pins.get("variance-ratios").path(),matrix.columns(),precision);
                meta.put("variance_precision",precision);
                meta.put("pc_selection","cumulative variance strictly below 0.5");
            }
            if (selected != width)
                for (int i = 0; i < data.length; i++) data[i] = Arrays.copyOf(data[i],selected);
            meta.put("selected_pcs",selected);
        }
        if (!only && ids.size() > 100_000)
            throw new IOException("Use --graph-only true for more than 100000 observations");
        var stages = UmatInputs.stages(ids,pins.get("stages").path(),pins.get("stage-order").path());
        List<Pin> ranks = ranked ? UmatInputs.ranks(pins.get("pair-knn").path(),stages.order()) : List.of();
        var graph = UmatGraph.build(dir,ids,stages,data,ranks,neighbors,solver.equals("newton"),warnings);
        meta.put("stage_order",stages.order());
        meta.put("requested_neighbors",neighbors);
        meta.put("pair_search",ranked ? "supplied ranks" : "exact euclidean");
        meta.put("solver",solver);
        meta.put("graph_only",only);
        if (!only) meta.put("min_dist",minDist);
        UmapNative.layout(o,dir,meta,warnings,ids,graph,2,seed,init,curve,
                pins.containsKey("initial") ? pins.get("initial").path() : null,only);
        for (Pin pin : pins.values()) pin.check();
        for (Pin pin : ranks) pin.check();
    }
}
