/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.embedding.UmapFuzzy;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Adjacent-stage Scanpy neighborhoods with replacement on overlapping diagonal blocks. */
final class UmatGraph {
    private UmatGraph() {}

    private record Row(int[] columns, double[] weights) {}
    private record Pair(int[][] indices, double[][] distances, UmapFuzzy.Graph graph) {}

    static UmapTables.Edges build(Path dir, List<String> ids, UmatInputs.Stages stages,
                                   double[][] points, List<AnalysisFileSupport.Pin> ranks, int requested,
                                   boolean newton, List<String> warnings) throws IOException {
        var order = stages.order();
        int[] labels = stages.labels();
        Row[] rows = new Row[ids.size()];
        long slots = 0;
        int directed = 0;
        try (var links = output(dir,"distances.tsv","source","target","distance");
             var audit = output(dir,"pairs.tsv","left_stage","right_stage","observations","neighbors",
                     "distance_entries","graph_edges","superseded_edges","retained_edges","rank_sha256")) {
            for (int p = 0; p + 1 < order.size(); p++) {
                int[] subset = stages.pair(p);
                int n = subset.length;
                int k = requested > n ? 1 + n/2 : requested;
                String title = order.get(p) + " / " + order.get(p+1);
                if (k != requested)
                    warnings.add("WARNING. " + title + " has " + n + " observations. Scanpy reduces K to " + k
                            + ". Verify the effective counts in pairs.tsv.");
                slots += (long)n * (k-1);
                if (slots > 10_000_000 || slots * 100 > Runtime.getRuntime().maxMemory() / 2)
                    throw new IOException("UMAT neighborhood capacity exceeded. Check the lineage, K and Java heap");
                AnalysisFileSupport.Pin file = ranks.isEmpty() ? null : ranks.get(p);
                Pair pair = compute(ids,subset,points,file,k,newton,warnings);
                var g = pair.graph;
                boolean last = p + 2 == order.size();
                int distances = 0, kept = 0;
                // Each right-right block except the last will be reassigned in full.
                // Skip it even where the later graph has a zero.
                for (int i = 0; i < n; i++) {
                    int from = subset[i];
                    boolean restrict = !last && labels[from] == p+1;
                    for (int v = 0; v < k-1; v++) {
                        int to = subset[pair.indices[i][v]];
                        double distance = pair.distances[i][v];
                        if (distance == 0 || (restrict && labels[to] == p+1)) continue;
                        links.printRecord(ids.get(from),ids.get(to),distance);
                        distances++;
                    }
                    int previous = rows[from] == null ? 0 : rows[from].columns.length;
                    rows[from] = merge(rows[from],g,i,subset,labels,restrict ? p+1 : -1);
                    kept += rows[from].columns.length - previous;
                }
                directed += kept;
                audit.printRecord(order.get(p),order.get(p+1),n,k,distances,g.columns().length/2,
                        (g.columns().length-kept)/2,kept/2,file == null ? "NA" : file.sha256());
            }
        }
        int[] offsets = new int[rows.length+1], columns = new int[directed];
        double[] values = new double[directed];
        for (int i = 0; i < rows.length; i++) {
            int width = rows[i].columns.length;
            System.arraycopy(rows[i].columns,0,columns,offsets[i],width);
            System.arraycopy(rows[i].weights,0,values,offsets[i],width);
            offsets[i+1] = offsets[i]+width;
            rows[i] = null;
        }
        return new UmapTables.Edges(offsets,columns,values);
    }

    private static Pair compute(List<String> ids, int[] subset, double[][] points, AnalysisFileSupport.Pin file,
                                int k, boolean newton, List<String> warnings) throws IOException {
        int n = subset.length;
        if (n < 3) throw new IOException("Each adjacent stage pair needs at least three observations. Check labels and order");
        int[][] targets;
        double[][] distances;
        if (file == null) {
            if ((long)n*(n-1)/2 > 200_000_000L/points[0].length)
                throw new IOException("Exact search exceeds 200 million feature comparisons in a stage pair. Supply --nodes and --pair-knn");
            if (n >= 4096)
                warnings.add("WARNING. Exact Euclidean search for a large pair. Use --pair-knn to reproduce a specific approximate neighbor search.");
            double[][] local = new double[n][];
            for (int i = 0; i < n; i++) local[i] = points[subset[i]];
            var nearest = ScanpyNeighbors.searchNonSelf(local,k-1,"euclidean",warnings);
            targets = nearest.indices();
            distances = nearest.distances();
        } else {
            var local = UmapTables.ranked(file.path(),null,1);
            if (local.ids().size() != n || local.indices()[0].length != k-1)
                throw new IOException("Expected " + n + " observations with " + (k-1) + " nonself neighbors each in " + file.path());
            for (int i = 0; i < n; i++)
                if (!local.ids().get(i).equals(ids.get(subset[i])))
                    throw new IOException("Rank file must contain exactly the paired stages in node order. Check " + file.path());
            targets = local.indices();
            distances = local.distances();
            file.check();
        }
        return new Pair(targets,distances,UmapFuzzy.scanpy(targets,distances,newton));
    }

    // Consecutive pairs contribute disjoint, sorted columns. Merge in original node order.
    private static Row merge(Row old, UmapFuzzy.Graph g, int row, int[] subset, int[] labels, int omit) {
        int begin = g.offsets()[row], end = g.offsets()[row+1];
        int previous = old == null ? 0 : old.columns.length;
        int size = previous;
        for (int j = begin; j < end; j++)
            if (labels[subset[g.columns()[j]]] != omit) size++;
        int[] columns = new int[size];
        double[] weights = new double[size];
        int i = 0, pos = 0;
        for (int j = begin; j < end; j++) {
            int to = subset[g.columns()[j]];
            if (labels[to] == omit) continue;
            while (i < previous && old.columns[i] < to) {
                columns[pos] = old.columns[i];
                weights[pos++] = old.weights[i++];
            }
            columns[pos] = to;
            weights[pos++] = g.weights()[j];
        }
        if (i < previous) {
            System.arraycopy(old.columns,i,columns,pos,previous-i);
            System.arraycopy(old.weights,i,weights,pos,previous-i);
        }
        return new Row(columns,weights);
    }
}
