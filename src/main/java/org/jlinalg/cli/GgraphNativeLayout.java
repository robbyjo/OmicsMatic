/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.Map;
import org.jlinalg.mrpresso.MrPressoRandom;

/** Noncircular linear positions and the igraph 2.0.3 exact pairwise 2-D FR recurrence. */
final class GgraphNativeLayout {
    private GgraphNativeLayout() { }

    static Map<String,Object> write(GgraphNative.Graph graph, Map<String,String> opts, Path products) throws IOException {
        int n = graph.nodes().rows().size();
        double[] x = new double[n], y = new double[n];
        String algorithm = FollowupSupport.required(opts, "algorithm");
        Map<String,Object> info = new LinkedHashMap<>();
        info.put("algorithm", algorithm);
        info.put("vertices", n);
        info.put("edges", graph.from().length);
        switch (algorithm) {
            case "linear" -> {
                if (opts.containsKey("seed") || opts.containsKey("iterations") || opts.containsKey("weights"))
                    throw new IllegalArgumentException("Seed, iterations and attraction weights apply to FR.");
                for (int i = 0; i < n; i++) x[i] = i+1;
            }
            case "fr" -> {
                if (n > 1000) throw new IllegalArgumentException("Above 1000 vertices igraph auto selects a grid. Use render-original for that layout.");
                int seed = Integer.parseInt(FollowupSupport.required(opts,"seed"));
                int iterations = FollowupSupport.integer(opts,"iterations",500,0,Integer.MAX_VALUE);
                double[] weights = new double[graph.from().length];
                Arrays.fill(weights, 1.0);
                if (opts.containsKey("weights")) {
                    int col = graph.edges().column(FollowupSupport.required(opts,"weights"));
                    for (int i = 0; i < weights.length; i++) {
                        weights[i] = FollowupSupport.finite(graph.edges().rows().get(i)[col],"FR weight");
                        if (weights[i] <= 0) throw new IllegalArgumentException("FR attraction weights must be positive at edge " + (i+1));
                    }
                }
                layout(graph.from(), graph.to(), weights, x, y, seed, iterations);
                info.put("seed", seed);
                info.put("iterations", iterations);
                info.put("attraction_weights", opts.getOrDefault("weights","unit"));
            }
            default -> throw new IllegalArgumentException("Choose --algorithm linear or fr.");
        }
        GgraphNative.withCoordinates(graph.nodes(), x,y).write(products.resolve("nodes.tsv"));
        return info;
    }

    private static void layout(int[] from, int[] to, double[] weights, double[] x, double[] y, int seed, int iterations) {
        MrPressoRandom rng = new MrPressoRandom(seed, MrPressoRandom.Sampling.REJECTION);
        int n = x.length;
        double span = Math.sqrt(n);
        for (int i = 0; i < n; i++) {
            x[i] = -span/2 + span*rng.uniform();
            y[i] = -span/2 + span*rng.uniform();
        }
        boolean connected = connected(n,from,to);
        double gravity = n*span, temperature = span, cooling = span/iterations;
        double[] fx = new double[n], fy = new double[n];
        for (int iteration = 0; iteration < iterations; iteration++) {
            Arrays.fill(fx, 0);
            Arrays.fill(fy, 0);
            for (int v = 0; v < n; v++) {
                for (int u = v+1; u < n; u++) {
                    double dx = x[v]-x[u], dy = y[v]-y[u];
                    double square = dx*dx + dy*dy;
                    while (square == 0) {
                        dx = jitter(rng);
                        dy = jitter(rng);
                        square = dx*dx + dy*dy;
                    }
                    if (connected) {
                        dx /= square;
                        dy /= square;
                    } else {
                        double numerator = gravity-square*Math.sqrt(square);
                        double denominator = square*gravity;
                        dx = dx*numerator/denominator;
                        dy = dy*numerator/denominator;
                    }
                    fx[v] += dx;
                    fy[v] += dy;
                    fx[u] -= dx;
                    fy[u] -= dy;
                }
            }
            for (int i = 0; i < from.length; i++) {
                int v = from[i], u = to[i];
                double dx = x[v]-x[u], dy = y[v]-y[u];
                double force = Math.sqrt(dx*dx + dy*dy)*weights[i];
                fx[v] -= dx*force;
                fy[v] -= dy*force;
                fx[u] += dx*force;
                fy[u] += dy*force;
            }
            for (int v = 0; v < n; v++) {
                double dx = fx[v] + jitter(rng), dy = fy[v] + jitter(rng);
                double norm = Math.sqrt(dx*dx + dy*dy);
                if (norm > temperature) {
                    dx *= temperature/norm;
                    dy *= temperature/norm;
                }
                if (norm > 0) {
                    x[v] += dx;
                    y[v] += dy;
                }
            }
            temperature -= cooling;
        }
    }

    private static double jitter(MrPressoRandom rng) { return -1e-9 + 2e-9*rng.uniform(); }

    private static boolean connected(int n, int[] from, int[] to) {
        int[] parent = new int[n];
        for (int i = 0; i < n; i++) parent[i] = i;
        int components = n;
        for (int i = 0; i < from.length; i++) {
            int a = representative(parent,from[i]), b = representative(parent,to[i]);
            if (a != b) { parent[a] = b; components--; }
        }
        return components <= 1;
    }

    private static int representative(int[] parent,int i) {
        while (parent[i] != i) {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        return i;
    }
}
