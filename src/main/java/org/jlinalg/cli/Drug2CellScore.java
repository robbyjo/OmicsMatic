/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import java.util.concurrent.ThreadLocalRandom;

final class Drug2CellScore {
    private Drug2CellScore() {}
    static final Set<String> OPTIONS = Set.of("expression","h5ad","sets","categories","layer","use-raw","dtype",
            "method","n-bins","ctrl-size","seed");

    static void run(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings) throws Exception {
        String method = options.getOrDefault("method","mean");
        if (!Set.of("mean","seurat").contains(method)) throw new IOException("Choose --method mean or seurat");
        int bins = Integer.parseInt(options.getOrDefault("n-bins","25"));
        int controls = Integer.parseInt(options.getOrDefault("ctrl-size","50"));
        long seed = options.containsKey("seed") ? Long.parseLong(options.get("seed")) : ThreadLocalRandom.current().nextLong(1L << 32);
        if (seed < 0 || seed > 0xffffffffL) throw new IOException("--seed must be an unsigned 32-bit integer");
        var paths = new HashMap<>(options);
        if (!paths.containsKey("sets")) {
            String value = System.getenv("DRUG2CELL_TARGETS");
            if (value == null || value.isBlank()) throw new VariantScoreAnalysis.Unavailable(
                    "Supply --sets FILE with set and gene columns, or point DRUG2CELL_TARGETS to a previously exported target-library.tsv");
            paths.put("sets", value);
        }
        var sets = Drug2CellSets.read(GgdistData.file(paths,"sets",manifest),options.get("categories"));
        try (Drug2CellMatrix matrix = open(options,manifest,warnings)) {
            if (matrix instanceof Drug2CellH5ad h5) h5.prepare(dir);
            double[] means = null;
            if (method.equals("seurat")) {
                means = matrix.geneMeans();
                manifest.put("seed", seed);
                manifest.put("n_bins", bins);
                manifest.put("ctrl_size", controls);
            }
            var plan = Drug2CellNative.prepare(matrix.genes(), sets, method, bins, controls, seed, means);
            manifest.put("method", method);
            manifest.put("expression_source", matrix.location());
            manifest.put("input_float32", matrix.float32());
            manifest.put("sparse", matrix.sparse());
            manifest.put("genes", matrix.genes().length);
            manifest.put("target_sets", sets.size());
            manifest.put("matched_sets", plan.setNames().size());
            if (!plan.droppedSets().isEmpty()) {
                try (var dropped = VariantScoreAnalysis.output(dir,"unmatched-sets.tsv","set")) {
                    for (String set : plan.droppedSets()) dropped.printRecord(set);
                }
                warnings.add(plan.droppedSets().size() + " sets had no matching expression columns and were omitted. See unmatched-sets.tsv and check the gene identifier convention.");
            }
            String[] header = new String[plan.setNames().size()+1];
            header[0] = "cell";
            for (int j = 1; j < header.length; j++) header[j] = plan.setNames().get(j-1);
            long[] counts = new long[2];
            try (var scores = VariantScoreAnalysis.output(dir,"scores.tsv",header)) {
                matrix.visit((cell, indices, x) -> {
                    double[] values = indices == null ? plan.score(x) : plan.scoreSparse(indices,x);
                    Object[] record = new Object[values.length+1];
                    record[0] = cell;
                    for (int j = 0; j < values.length; j++) {
                        record[j+1] = values[j];
                        if (!Double.isFinite(values[j])) counts[1]++;
                    }
                    scores.printRecord(record);
                    counts[0]++;
                });
            }
            if (counts[0] == 0) throw new IOException("The expression matrix contains no cells");
            manifest.put("cells",counts[0]);
            manifest.put("nonfinite_scores",counts[1]);
            if (counts[1] != 0) warnings.add(counts[1] + " scores were nonfinite. Check expression values and control bins before interpreting these results.");
            try (var targets = VariantScoreAnalysis.output(dir,"targets.tsv","set","gene")) {
                for (int i = 0; i < plan.setNames().size(); i++)
                    for (String gene : plan.matchedGenes().get(i)) targets.printRecord(plan.setNames().get(i),gene);
            }
        }
    }

    private static Drug2CellMatrix open(Map<String,String> o, Map<String,Object> manifest, List<String> warnings) throws IOException {
        if (o.containsKey("h5ad") == o.containsKey("expression")) throw new IOException("Supply exactly one of --h5ad or --expression");
        if (o.containsKey("h5ad")) {
            if (o.containsKey("dtype")) throw new IOException("--dtype applies to TSV input. H5AD uses its stored expression dtype");
            boolean raw = switch (o.getOrDefault("use-raw","false")) {
                case "true" -> true;
                case "false" -> false;
                default -> throw new IOException("Use --use-raw true or false");
            };
            return Drug2CellH5ad.open(GgdistData.file(o,"h5ad",manifest),o.get("layer"),raw,warnings);
        }
        if (o.containsKey("layer") || o.containsKey("use-raw")) throw new IOException("--layer and --use-raw require --h5ad");
        return new Drug2CellMatrix.Tsv(GgdistData.file(o,"expression",manifest),o.getOrDefault("dtype","float64"));
    }
}
