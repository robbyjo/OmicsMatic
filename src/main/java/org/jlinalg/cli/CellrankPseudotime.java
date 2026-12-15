/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import org.jlinalg.genetics.PopsOrder;

/** CellRank's forward hard and soft bias on supplied graph connectivities. */
final class CellrankPseudotime {
    private CellrankPseudotime() {}

    record Scheme(String name, double fraction, double b, double nu) {
        static Scheme parse(Map<String,String> options) throws IOException {
            String name = options.getOrDefault("threshold-scheme", "hard");
            if (!name.equals("hard") && !name.equals("soft"))
                throw new IOException("Choose hard or soft for --threshold-scheme");
            if (name.equals("hard") && (options.containsKey("b") || options.containsKey("nu"))
                    || name.equals("soft") && options.containsKey("frac-to-keep"))
                throw new IOException("Use --frac-to-keep with hard, and --b and --nu with soft");
            double fraction = Double.parseDouble(options.getOrDefault("frac-to-keep", "0.3"));
            double b = Double.parseDouble(options.getOrDefault("b", "10"));
            double nu = Double.parseDouble(options.getOrDefault("nu", "0.5"));
            if (!(fraction >= 0 && fraction <= 1) || !Double.isFinite(b) || !(nu > 0 && Double.isFinite(nu)))
                throw new IOException("Use a fraction in [0,1], a finite --b and a positive finite --nu");
            return new Scheme(name, fraction, b, nu);
        }

        void apply(int row, int[] neighbors, double[] weights, double[] time) {
            if (name.equals("hard")) {
                int keep = Math.min(30, (int) Math.floor(weights.length * fraction));
                // CellRank reverses NumPy's default indirect quicksort, including its ordering of ties.
                int[] order = PopsOrder.argsort(weights);
                for (int rank = 0; rank < order.length - keep; rank++) {
                    int edge = order[rank];
                    if (time[neighbors[edge]] < time[row]) weights[edge] = 0;
                }
            } else {
                for (int edge = 0; edge < weights.length; edge++) {
                    double dt = time[row] - time[neighbors[edge]];
                    if (dt > 0) weights[edge] *= 2.0 / Math.pow(1.0 + Math.exp(b * dt), 1.0 / nu);
                }
            }
        }
    }

    static void write(CellrankData data, double[] time, Map<String,String> options, Path output,
                      Map<String,Object> manifest, List<String> warnings) throws IOException {
        var scheme = Scheme.parse(options);
        String key = CellrankCli.key(options.getOrDefault("graph", "connectivities"));
        var graph = data.matrix("obsp/" + key);
        int cells = time.length;
        graph.shape(cells, cells);
        for (double value : time) if (!Double.isFinite(value))
            throw new IOException("Pseudotime contains undefined values. Restore variation in the selected expression layer");
        int[] degree = new int[cells];
        graph.visitGraph((row, col, weight) -> degree[row]++);
        int[][] neighbors = new int[cells][];
        double[][] weights = new double[cells][];
        for (int row = 0; row < cells; row++) {
            neighbors[row] = new int[degree[row]];
            weights[row] = new double[degree[row]];
        }
        int[] cursor = new int[cells];
        graph.visitGraph((row, col, weight) -> {
            if (!(weight >= 0 && Double.isFinite(weight)))
                throw new IOException("Graph contains negative or nonfinite connectivity at " + data.cells[row]);
            int edge = cursor[row]++;
            neighbors[row][edge] = col;
            weights[row][edge] = weight;
        });
        long nonzeros = 0;
        int[] parent = new int[cells];
        Arrays.setAll(parent, i -> i);
        int components = cells;
        double[] sums = new double[cells];
        boolean normalize = false;
        for (int row = 0; row < cells; row++) {
            scheme.apply(row, neighbors[row], weights[row], time);
            for (int edge = 0; edge < weights[row].length; edge++) {
                double weight = weights[row][edge];
                if (weight == 0) continue;
                nonzeros++;
                sums[row] += weight;
                int a = root(parent, row), b = root(parent, neighbors[row][edge]);
                if (a != b) { parent[a] = b; components--; }
            }
            if (!(sums[row] > 0 && Double.isFinite(sums[row])))
                throw new IOException("No finite positive outgoing mass after pseudotime bias at cell " + data.cells[row]
                        + ". Check its neighbors, pseudotime and selected threshold scheme");
            if (Math.abs(sums[row] - 1) > 1e-8 + 1e-12) normalize = true;
        }
        if (components > 1) warnings.add("Biased neighbor graph has " + components + " weakly connected components.");
        try (var writer = Files.newBufferedWriter(output.resolve("transition.mtx"))) {
            writer.write("%%MatrixMarket matrix coordinate real general\n");
            writer.write(cells + " " + cells + " " + nonzeros + "\n");
            for (int row = 0; row < cells; row++) {
                for (int edge = 0; edge < weights[row].length; edge++) {
                    double weight = weights[row][edge];
                    if (weight != 0) writer.write((row + 1) + " " + (neighbors[row][edge] + 1) + " "
                            + (normalize ? weight / sums[row] : weight) + "\n");
                }
            }
        }
        manifest.put("graph", key);
        manifest.put("threshold_scheme", scheme.name());
        if (scheme.name().equals("hard")) manifest.put("frac_to_keep", scheme.fraction());
        else { manifest.put("b", scheme.b()); manifest.put("nu", scheme.nu()); }
        manifest.put("transition_nnz", nonzeros);
        manifest.put("weakly_connected_components", components);
    }

    private static int root(int[] parent, int x) {
        while (parent[x] != x) { parent[x] = parent[parent[x]]; x = parent[x]; }
        return x;
    }
}
