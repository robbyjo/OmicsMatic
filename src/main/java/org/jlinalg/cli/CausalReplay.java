/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.apache.commons.csv.CSVRecord;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Reconstruct the four LIANA+ objective components from raw single-condition solver variables. */
final class CausalReplay {
    private CausalReplay() {}

    record Terms(double total, double loss, double edge, double node, double noise) {}
    private static final double RESIDUAL = 1e-5;

    static void verify(Path dir, CausalTopology graph, Map<String,Double> inputs, Map<String,Double> outputs,
                       Map<String,Double> weights, Terms[] terms) throws IOException {
        int n = graph.vertices.size(), m = graph.edges.size();
        int unmeasured = n - inputs.size() - outputs.size() - 4;
        try (var signals = stream(dir.resolve("signals.bin.gz"));
             var states = stream(dir.resolve("states.bin.gz"));
             var fits = open(dir.resolve("fits.tsv"), "source","source_type","source_weight","source_pred_val",
                     "target","target_type","target_weight","target_pred_val","edge_type","edge_pred_val","seed");
             var layers = CausalLayers.output(dir);
             var report = Files.newBufferedWriter(dir.resolve("objective-checks.tsv"))) {
            var rows = fits.iterator();
            report.write("seed\treplayed_loss\treplayed_edge\treplayed_node\treplayed_noise\treplayed_total"
                    + "\tactive_unmeasured\tflows_without_signal\texported_signals\n");
            if (signals.readInt() != unmeasured) throw new IOException("Inconsistent unmeasured vertex count");
            for (int seed = 0; seed < terms.length; seed++) {
                if (states.readInt() != seed || states.readInt() != n || states.readInt() != m
                        || signals.readInt() != seed || signals.readInt() != m)
                    throw error(seed, "Wrong seed or solver dimensions");
                var selectedGraph = new CausalLayers(seed);
                var rng = new AltAnalyzePcg64(seed);
                double[] state = new double[n], balance = new double[n];
                boolean[] positive = new boolean[n], negative = new boolean[n];
                var loss = new Sum();
                var node = new Sum();
                int active = 0;
                for (int i = 0; i < n; i++) {
                    String name = graph.vertices.get(i);
                    double a = states.readDouble(), b = states.readDouble();
                    checkPair(seed, a, b);
                    state[i] = a - b;
                    if (name.startsWith("_")) {
                        if ((name.equals("_s") || name.equals("_meas_c0")) && a < 0.5)
                            throw error(seed, "Inactive required artificial vertex");
                        continue;
                    }
                    Double score = inputs.getOrDefault(name, outputs.get(name));
                    if (score != null) {
                        loss.add(score > 0 ? score * (1 - state[i]) : -score * (1 + state[i]));
                    } else {
                        // Every retained unmeasured vertex consumes a draw, even when inactive.
                        Double weight = weights.get(name);
                        double cost = weight == null ? 10 : weight < 0.1 ? 1 : 0.1;
                        node.add((cost + (0.005 + 0.005 * uniform(rng))) * (a + b));
                        if (a + b > 0.5) active++;
                    }
                }

                var edge = new Sum();
                var noise = new Sum();
                int silent = 0, exported = 0;
                for (var e : graph.edges) {
                    double a = signals.readDouble(), b = signals.readDouble();
                    checkPair(seed, a, b);
                    double indicator = states.readDouble(), flow = states.readDouble();
                    boolean selected = Math.abs(a - b) > 0.5;
                    // The pinned backend uses positive flow indicators, a 0.001 lower bound and capacity 10.
                    if (!binary(indicator) || !Double.isFinite(flow)
                            || flow < -RESIDUAL || flow > 10 + RESIDUAL
                            || flow < 0.001 * indicator - RESIDUAL || flow > 10 * indicator + RESIDUAL
                            || (e.to() < 0 && flow < 0.00101 - RESIDUAL)
                            || (selected && indicator < 0.5))
                        throw error(seed, "Inconsistent edge flow or indicator");
                    edge.add(indicator);
                    noise.add((0.01 + 0.01 * uniform(rng)) * (a + b));
                    if (e.from() >= 0) balance[e.from()] -= flow;
                    if (e.to() >= 0) balance[e.to()] += flow;
                    if (e.to() >= 0 && graph.vertices.get(e.to()).equals("_meas_c0")
                            && selected != (Math.abs(state[e.from()]) > 0.5))
                        throw error(seed, "Inconsistent output measurement");
                    if (!selected) {
                        if (indicator > 0.5) silent++;
                        continue;
                    }
                    if (e.to() >= 0) (a > b ? positive : negative)[e.to()] = true;
                    if (!rows.hasNext()) throw error(seed, "Missing signal row");
                    CSVRecord row = rows.next();
                    if (!Integer.toString(seed).equals(field(row,"seed"))
                            || value(row,"edge_type") != e.sign()
                            || Math.abs(value(row,"edge_pred_val") - (a - b)) > 1e-12
                            || (e.sign() != 0 && Math.rint(state[e.from()]) * e.sign() != Math.rint(a - b)))
                        throw error(seed, "Inconsistent signal or interaction sign");
                    endpoint(row, seed, graph, state, e.from(), "source", "input", inputs);
                    endpoint(row, seed, graph, state, e.to(), "target", "output", outputs);
                    selectedGraph.add(row);
                    exported++;
                }
                for (int i = 0; i < n; i++) {
                    if (Math.abs(balance[i]) > RESIDUAL) throw error(seed, "Unbalanced flow at vertex " + i);
                    if ((state[i] > 0.5 && !positive[i]) || (state[i] < -0.5 && !negative[i]))
                        throw error(seed, "Missing incoming signal at vertex " + i);
                }
                selectedGraph.write(layers);
                double total = loss.sum + 0.2 * edge.sum + node.sum + noise.sum;
                Terms t = terms[seed];
                compare(seed, "loss", loss.sum, t.loss());
                compare(seed, "edge", edge.sum, t.edge());
                compare(seed, "node", node.sum, t.node());
                compare(seed, "noise", noise.sum, t.noise());
                compare(seed, "total", total, t.total());
                report.write(seed+"\t"+loss.sum+"\t"+edge.sum+"\t"+node.sum+"\t"+noise.sum+"\t"+total
                        +"\t"+active+"\t"+silent+"\t"+exported+"\n");
            }
            if (rows.hasNext() || states.read() != -1 || signals.read() != -1)
                throw new IOException("Trailing solver records. Check the pinned runtime");
        } catch (EOFException ex) {
            throw new IOException("Incomplete solver arrays. Check the runtime and available space", ex);
        }
    }

    private static void endpoint(CSVRecord row, int seed, CausalTopology graph, double[] state, int index,
                                 String key, String role, Map<String,Double> scores) throws IOException {
        String name = index < 0 ? "" : graph.vertices.get(index);
        Double score = scores.get(name);
        if (!name.equals(row.get(key)) || !(score == null ? "unmeasured" : role).equals(field(row,key+"_type"))
                || value(row,key+"_weight") != (score == null ? 0 : score)
                || Math.abs(value(row,key+"_pred_val") - (index < 0 ? 0 : state[index])) > 1e-12)
            throw error(seed, "Inconsistent fitted " + key + " label, role, score or state");
    }

    private static double value(CSVRecord row, String column) throws IOException {
        return number(field(row,column), column);
    }

    private static DataInputStream stream(Path path) throws IOException {
        return new DataInputStream(new BufferedInputStream(new GZIPInputStream(Files.newInputStream(path))));
    }

    private static void compare(int seed, String key, double x, double reported) throws IOException {
        if (!Double.isFinite(x) || !Double.isFinite(reported)
                || Math.abs(x - reported) > 1e-10 + 1e-12 * Math.max(Math.abs(x),Math.abs(reported)))
            throw error(seed, "Inconsistent replayed " + key);
    }

    private static boolean binary(double x) {
        return Math.abs(x) <= RESIDUAL || Math.abs(x - 1) <= RESIDUAL;
    }

    private static void checkPair(int seed, double a, double b) throws IOException {
        if (!binary(a) || !binary(b) || (a > 0.5 && b > 0.5))
            throw error(seed, "Invalid activation or inhibition");
    }

    private static double uniform(AltAnalyzePcg64 rng) {
        return (rng.raw() >>> 11) * 0x1.0p-53;
    }

    private static IOException error(int seed, String message) {
        return new IOException(message + " at seed " + seed + ". Check input order, scores and pinned solver versions");
    }

    private static final class Sum {
        double sum, correction;
        void add(double value) {
            double term = value - correction;
            double next = sum + term;
            correction = (next - sum) - term;
            sum = next;
        }
    }
}
