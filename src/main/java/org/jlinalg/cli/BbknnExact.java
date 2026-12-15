/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class BbknnExact {
    private BbknnExact() {}
    static final Set<String> OPTIONS = Set.of("edition", "embedding", "metadata", "cell-col", "batch-col",
            "neighbors-within-batch", "n-pcs", "trim", "metric", "set-op-mix-ratio", "local-connectivity", "write-neighbors");

    static void run(Map<String, String> opt, Path dir, Map<String, Object> manifest, List<String> warnings) throws IOException {
        String edition = FollowupSupport.required(opt, "edition");
        if (!Set.of("1.4.1", "1.5.1").contains(edition)) throw new IOException("--edition must be 1.4.1 or 1.5.1");
        int k = FollowupSupport.integer(opt, "neighbors-within-batch", 3, 1, Integer.MAX_VALUE);
        int nPcs = FollowupSupport.integer(opt, "n-pcs", 50, 1, Integer.MAX_VALUE);
        Integer trim = opt.containsKey("trim") ? Integer.valueOf(opt.get("trim")) : null;
        String metric = opt.getOrDefault("metric", "euclidean");
        double mix = FollowupSupport.number(opt, "set-op-mix-ratio", 1);
        double local = FollowupSupport.number(opt, "local-connectivity", 1);
        boolean rawNeighbors = FollowupSupport.bool(opt, "write-neighbors", false);
        Path embedding = GgdistData.file(opt, "embedding", manifest);
        Path metadata = GgdistData.file(opt, "metadata", manifest);
        var input = BbknnInputs.read(embedding, metadata, opt.getOrDefault("cell-col", "cell"), opt.getOrDefault("batch-col", "batch"), nPcs);
        var graph = BbknnGraph.compute(edition, input.coordinates(), input.batches(), k, nPcs, trim, metric, mix, local);

        try (var cells = VariantScoreAnalysis.output(dir, "cells.tsv", "cell", "batch")) {
            for (int i = 0; i < input.cells().size(); i++) cells.printRecord(input.cells().get(i), input.batches().get(i));
        }
        writeMatrix(dir.resolve("distances.mtx"), graph.distances());
        writeMatrix(dir.resolve("connectivities.mtx"), graph.connectivities());
        if (rawNeighbors) writeNeighbors(dir, input, graph);
        if (graph.connectivities().data().length == 0)
            warnings.add("The connectivity graph has no nonzero edges. Check the batch sizes, input coordinates and graph settings before downstream analysis.");
        manifest.put("bbknn_edition", edition);
        manifest.put("search", "exact");
        manifest.put("metric", metric);
        manifest.put("input_cells", input.cells().size());
        manifest.put("batches", input.batches().stream().distinct().count());
        manifest.put("input_components", input.availablePcs());
        manifest.put("used_components", input.coordinates()[0].length);
        manifest.put("neighbors_within_batch", k);
        manifest.put("reported_neighbors", graph.reportedNeighbors());
        manifest.put("effective_trim", graph.effectiveTrim());
        manifest.put("set_op_mix_ratio", mix);
        manifest.put("local_connectivity", local);
        manifest.put("distance_entries", graph.distances().data().length);
        manifest.put("connectivity_entries", graph.connectivities().data().length);
    }

    private static void writeMatrix(Path path, BbknnGraph.Sparse matrix) throws IOException {
        int[] ptr = matrix.indptr();
        int[] columns = matrix.indices();
        double[] weights = matrix.data();
        int n = ptr.length - 1;
        try (var writer = Files.newBufferedWriter(path)) {
            writer.write("%%MatrixMarket matrix coordinate real general\n");
            writer.write(n + " " + n + " " + weights.length + "\n");
            for (int row = 0; row < n; row++) {
                for (int j = ptr[row]; j < ptr[row + 1]; j++) {
                    writer.write((row + 1) + " " + (columns[j] + 1) + " " + weights[j] + "\n");
                }
            }
        }
    }

    private static void writeNeighbors(Path dir, BbknnInputs input, BbknnGraph.Result graph) throws IOException {
        try (var rows = VariantScoreAnalysis.output(dir, "neighbors.tsv", "cell", "rank", "neighbor", "neighbor_batch", "distance")) {
            int[][] neighbors = graph.neighborIndices();
            double[][] distances = graph.neighborDistances();
            for (int i = 0; i < neighbors.length; i++) {
                for (int j = 0; j < neighbors[i].length; j++) {
                    int other = neighbors[i][j];
                    rows.printRecord(input.cells().get(i), j + 1, input.cells().get(other), input.batches().get(other), distances[i][j]);
                }
            }
        }
    }
}
