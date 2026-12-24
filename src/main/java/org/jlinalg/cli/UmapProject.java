/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.embedding.UmapLayout;
import org.jlinalg.embedding.UmapTransform;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Bind the reference representation to its fixed coordinates and project only the query rows. */
final class UmapProject {
    private UmapProject() {}

    static void run(Map<String,String> o, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        boolean ranked = o.containsKey("query-knn");
        if (!o.containsKey("reference-embedding") || ranked == o.containsKey("query")
                || ranked == o.containsKey("matrix"))
            throw new IOException("Use --reference-embedding with either --matrix REF --query QUERY or --query-knn RANKS");
        for (String key : List.of("nodes","graph","knn","knn-mode","init","initial","seed","set-op-mix-ratio"))
            if (o.containsKey(key))
                throw new IOException("Remove --" + key + " for projection. Use --transform-seed for query optimization");
        if (ranked && (o.containsKey("neighbors") || o.containsKey("metric")))
            throw new IOException("Omit --neighbors and --metric for supplied query neighbors");
        int d = integer(o,"components",2,2,3);
        int training = o.containsKey("epochs") ? integer(o,"epochs",0,3,1_000_000) : 0;
        double minDist = number(o,"min-dist",0.1), spread = number(o,"spread",1);
        var settings = new UmapTransform.Settings(training,Long.parseLong(o.getOrDefault("transform-seed","42")),
                UmapLayout.curve(minDist,spread),number(o,"learning-rate",1),
                integer(o,"negative-sample-rate",5,1,10000),number(o,"repulsion-strength",1),
                number(o,"local-connectivity",1));
        var pins = new TreeMap<String,Impute5Original.Pin>();
        for (String key : List.of("matrix","reference-embedding","query","query-knn")) if (o.containsKey(key)) {
            var pin = PhmTables.input(o,key);
            pins.put(key,pin);
            manifest.put(key.replace('-','_')+"_sha256",pin.sha256());
        }
        var map = UmapTables.matrix(pins.get("reference-embedding").path());
        var axes = d == 2 ? List.of("UMAP1","UMAP2") : List.of("UMAP1","UMAP2","UMAP3");
        if (!axes.equals(map.columns()) || map.ids().size() < 3)
            throw new IOException("Supply a fixed embedding of at least three references with columns " + axes);
        String metric = ranked ? "ranked" : o.getOrDefault("metric","euclidean");
        List<String> queries;
        int k;
        UmapTransform.Result result;
        if (ranked) {
            var table = UmapTables.ranked(pins.get("query-knn").path(),map.ids());
            k = table.indices()[0].length;
            queries = table.ids();
            result = UmapTransform.ranked(map.data(),table.indices(),table.distances(),settings);
        } else {
            boolean precomputed = metric.equals("precomputed");
            var ref = UmapTables.matrix(pins.get("matrix").path(),precomputed);
            if (!ref.ids().equals(map.ids()))
                throw new IOException("Reference IDs and order must match the embedding. Check for missing and extra IDs");
            var query = UmapTables.matrix(pins.get("query").path(),precomputed,ref.columns());
            queries = query.ids();
            k = integer(o,"neighbors",15,2,Integer.MAX_VALUE);
            if (k >= ref.ids().size()) {
                k = ref.ids().size()-1;
                warnings.add("WARNING. Reduced --neighbors to " + k + ". Check the original reference fit.");
            }
            if (!precomputed && ref.ids().size() >= 4096)
                warnings.add("WARNING. Search is exact. Large upstream models may use approximate neighbors. "
                        + "To reproduce a known search supply its ranked query neighbors.");
            result = UmapTransform.project(ref.data(),map.data(),query.data(),k,metric,settings);
            if (result.identity())
                warnings.add("WARNING. Query and reference matrices match in float32. Returned the original map in "
                        + "row order without optimizing. Check query identifiers before using these coordinates.");
        }
        if (result.isolated() > 0)
            warnings.add("WARNING. " + result.isolated() + " queries have no positive membership and retain NA positions. "
                    + "Review the distances, cosine cutoff and reference coverage.");
        if (result.prunedRows() > 0)
            warnings.add("WARNING. " + result.prunedRows() + " queries lost all edges during pruning. "
                    + "Their coordinates remain at initialization. Review neighbors and the reference epoch setting.");
        if (result.epochs() == 1)
            warnings.add("WARNING. A single projection epoch leaves initial coordinates unchanged. Check --epochs.");
        if (!result.identity()) {
            try (var bandwidths = output(dir,"bandwidths.tsv","obs_id","sigma","rho");
                 var edges = output(dir,"neighbors.tsv","obs_id","rank","neighbor","distance","weight","retained")) {
                for (int i = 0; i < queries.size(); i++) {
                    bandwidths.printRecord(queries.get(i),result.sigma()[i],result.rho()[i]);
                    for (int j = 0; j < k; j++) {
                        int p = i*k+j;
                        float w = result.weights()[p];
                        edges.printRecord(queries.get(i),j+1,map.ids().get(result.neighbors()[p]),
                                result.distances()[p],w,w > 0 && w >= result.cutoff());
                    }
                }
            }
        }
        UmapNative.positions(dir,"initial.tsv",queries,result.initial(),d);
        UmapNative.positions(dir,"results.tsv",queries,result.coordinates(),d);
        manifest.put("engine","java");
        manifest.put("operation","transform");
        manifest.put("reference_observations",map.ids().size());
        manifest.put("observations",queries.size());
        manifest.put("dimensions",d);
        manifest.put("effective_neighbors",k);
        manifest.put("metric",metric);
        manifest.put("input_equals_reference",result.identity());
        manifest.put("isolates",result.isolated());
        manifest.put("fully_pruned_queries",result.prunedRows());
        manifest.put("retained_edges",result.retained());
        manifest.put("training_epochs",training == 0 ? "auto" : training);
        manifest.put("epochs",result.epochs());
        manifest.put("transform_seed",settings.seed());
        manifest.put("min_dist",minDist);
        manifest.put("spread",spread);
        manifest.put("curve_a",settings.curve().a());
        manifest.put("curve_b",settings.curve().b());
        manifest.put("learning_rate",settings.learningRate()/4);
        manifest.put("negative_sample_rate",settings.negativeSampleRate());
        manifest.put("repulsion_strength",settings.repulsion());
        manifest.put("local_connectivity",settings.localConnectivity());
        manifest.put("adjusted_local_connectivity",Math.max(0,settings.localConnectivity()-1));
        for (var pin : pins.values()) pin.check();
    }
}
