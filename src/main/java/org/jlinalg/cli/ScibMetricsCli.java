/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;

final class ScibMetricsCli {
    private ScibMetricsCli() {}
    private static final String HELP = """
            scib-metrics <operation> --edition EDITION --out NEW [options]
              silhouettes --embedding coordinates.tsv --metadata cells.tsv --label-col KEY --batch-col KEY
                [--metrics label,batch,isolated] [--iso-threshold N] [--scale true|false]
              connectivity --cells cells.tsv --distances directed.mtx --metadata cells.tsv --label-col KEY
              lisi --cells cells.tsv --distances directed.mtx --metadata cells.tsv --label-col KEY --batch-col KEY
                [--perplexity P] [--scale true|false]
              agreement --metadata cells.tsv --label-col KEY --cluster-col KEY
              pcr --pre pre.tsv --post post.tsv --metadata cells.tsv --batch-col KEY
                [--n-components K] [--categorical true|false] [--scale true|false] [--precision float32|float64]
              aggregate --table scores-raw.tsv [--scale true|false] [--clean-names true|false]
              original --h5ad data.h5ad --batch-col KEY --label-col KEY --embeddings X_pca,X_scvi
                [--pre-embedding KEY] [--profile standard|r020] [--python PATH] [--metrics default|LIST]
            Native coordinate tables start with cell, followed by one column per dimension. Metadata use cell IDs.
            Supply the source 15-neighbor graph for connectivity and 90-neighbor graph for LISI.
            Native operations require --edition 0.3.3. Original runs require the selected Python release and its dependencies.
            See docs/scib-metrics.md for edition-specific runtime details.
            Exit 3 means a prerequisite is missing. Exit 2 means invalid inputs or a failed run.
            Open WARNINGS.md in the result directory for the required action.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || List.of(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            String op = args[0];
            var keys = new HashSet<>(switch (op) {
                case "silhouettes" -> Set.of("embedding","metadata","label-col","batch-col","iso-threshold","scale","metrics");
                case "agreement" -> Set.of("metadata","label-col","cluster-col");
                case "pcr" -> Set.of("pre","post","metadata","batch-col","n-components","scale","categorical","precision");
                case "aggregate" -> Set.of("table","scale","clean-names");
                case "connectivity" -> Set.of("cells","distances","metadata","label-col");
                case "lisi" -> Set.of("cells","distances","metadata","label-col","batch-col","perplexity","scale");
                case "original" -> ScibMetricsOriginal.OPTIONS;
                default -> throw new IllegalArgumentException("Unknown scib-metrics operation " + op);
            });
            keys.addAll(List.of("edition","out"));
            var opt = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),keys);
            return VariantScoreAnalysis.execute("scib-metrics",op,opt,out,err,(dir,manifest,warnings) -> {
                String edition = FollowupSupport.required(opt,"edition");
                manifest.put("edition",edition);
                if ("original".equals(op)) { ScibMetricsOriginal.run(opt,dir,manifest,warnings); return; }
                if (!"0.3.3".equals(edition))
                    throw new IllegalArgumentException("Native scoring implements edition 0.3.3. Use original with the required Python edition");
                if ("aggregate".equals(op)) {
                    boolean scale = flag(opt,"scale",true);
                    manifest.put("min_max_scale",scale);
                    ScibMetricsAggregate.run(GgdistData.file(opt,"table",manifest),dir.resolve("scores.tsv"),scale,flag(opt,"clean-names",true),warnings);
                    return;
                }
                var scores = new LinkedHashMap<String,Double>();
                Path metadata = GgdistData.file(opt,"metadata",manifest);
                switch (op) {
                    case "pcr" -> {
                        var pre = ScibMetricsInputs.embedding(GgdistData.file(opt,"pre",manifest));
                        var post = ScibMetricsInputs.embedding(GgdistData.file(opt,"post",manifest));
                        var batches = ScibMetricsInputs.metadata(metadata,pre.ids(),FollowupSupport.required(opt,"batch-col"))[0];
                        String precision = opt.getOrDefault("precision","float32");
                        if (!Set.of("float32","float64").contains(precision)) throw new IllegalArgumentException("Select --precision float32 or float64");
                        var p = ScibMetricsPcr.compare(pre.x(),post.align(pre.ids()),batches,flag(opt,"categorical",true),
                                integer(opt,"n-components"),flag(opt,"scale",true),precision.equals("float32"),warnings);
                        manifest.put("precision",precision);
                        manifest.put("cells",pre.ids().size());
                        scores.put("pcr_pre",p.pre());
                        scores.put("pcr_post",p.post());
                        scores.put("pcr_comparison",p.comparison());
                    }
                    case "agreement" -> {
                        var cells = MilopyTable.axis(metadata,"cell");
                        var group = ScibMetricsInputs.metadata(metadata,cells,FollowupSupport.required(opt,"label-col"),FollowupSupport.required(opt,"cluster-col"));
                        var a = ScibMetricsNative.clusterAgreement(group[0],group[1]);
                        manifest.put("cells",cells.size());
                        scores.put("nmi",a.nmi());
                        scores.put("ari",a.ari());
                    }
                    case "silhouettes" -> {
                        var x = ScibMetricsInputs.embedding(GgdistData.file(opt,"embedding",manifest));
                        var group = ScibMetricsInputs.metadata(metadata,x.ids(),FollowupSupport.required(opt,"label-col"),FollowupSupport.required(opt,"batch-col"));
                        var selected = List.of(opt.getOrDefault("metrics","label,batch,isolated").split(",",-1));
                        if (!Set.of("label","batch","isolated").containsAll(selected) || new HashSet<>(selected).size() != selected.size())
                            throw new IllegalArgumentException("Select unique --metrics from label,batch,isolated");
                        var s = ScibMetricsNative.silhouettes(x.x(),group[0],group[1],integer(opt,"iso-threshold"),flag(opt,"scale",true));
                        manifest.put("cells",x.ids().size());
                        manifest.put("eligible_batch_labels",s.eligibleBatchLabels());
                        manifest.put("isolated_labels",s.isolatedLabelCount());
                        if (selected.contains("batch") && s.eligibleBatchLabels()==0)
                            throw new IOException("No label contains multiple batches with a repeated batch. The original silhouette_batch has no eligible groups. Select --metrics label,isolated to run those scores");
                        if (selected.contains("label")) scores.put("silhouette_label",s.label());
                        if (selected.contains("batch")) scores.put("silhouette_batch",s.batch());
                        if (selected.contains("isolated")) scores.put("isolated_labels",s.isolated());
                    }
                    case "connectivity","lisi" -> {
                        var cells = MilopyTable.axis(GgdistData.file(opt,"cells",manifest),"cell");
                        int n = cells.size();
                        var g = MilopyMatrix.read(GgdistData.file(opt,"distances",manifest),n,n,true);
                        manifest.put("cells",n);
                        String label = FollowupSupport.required(opt,"label-col");
                        if ("connectivity".equals(op)) {
                            var truth = ScibMetricsInputs.metadata(metadata,cells,label)[0];
                            scores.put("graph_connectivity",ScibMetricsNative.graphConnectivity(g.offsets(),g.indices(),truth));
                        } else {
                            var group = ScibMetricsInputs.metadata(metadata,cells,label,FollowupSupport.required(opt,"batch-col"));
                            var r = ScibMetricsNativeLisi.compute(g.offsets(),g.indices(),g.values(),group[0],group[1],
                                    opt.containsKey("perplexity") ? Double.valueOf(opt.get("perplexity")) : null,flag(opt,"scale",true));
                            manifest.put("used_neighbors",r.usedNeighbors());
                            manifest.put("perplexity",r.effectivePerplexity());
                            scores.put("clisi_knn",r.clisi());
                            scores.put("ilisi_knn",r.ilisi());
                            try (var table = VariantScoreAnalysis.output(dir,"lisi.tsv","cell","label_lisi","batch_lisi")) {
                                for (int i = 0; i < n; i++) table.printRecord(cells.get(i),r.perCellLabel()[i],r.perCellBatch()[i]);
                            }
                        }
                    }
                    default -> throw new IllegalStateException(op);
                }
                try (var table = VariantScoreAnalysis.output(dir,"scores.tsv","metric","score")) {
                    for (var entry : scores.entrySet()) {
                        table.printRecord(entry.getKey(),entry.getValue());
                        if (!Double.isFinite(entry.getValue())) warnings.add(entry.getKey() + " is nonfinite. Inspect category counts, weights and the source metric's denominator before using it.");
                    }
                }
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See scib-metrics --help.");
            return 2;
        }
    }

    private static Integer integer(Map<String,String> options, String key) {
        return options.containsKey(key) ? Integer.valueOf(options.get(key)) : null;
    }

    private static boolean flag(Map<String,String> options, String key, boolean fallback) {
        return switch (options.getOrDefault(key,Boolean.toString(fallback))) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IllegalArgumentException("Select --" + key + " true or false");
        };
    }
}
