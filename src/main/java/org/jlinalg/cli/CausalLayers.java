/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;

/** A layer assignment for the selected signals of one single-condition CORNETO fit. */
final class CausalLayers {
    private static final Set<String> ARTIFICIAL = Set.of("_s", "_pert_c0", "_meas_c0", "_t");
    private static final class Vertex {
        final String name;
        final int state;
        final List<Vertex> next = new ArrayList<>();
        int incoming, pending, layer;
        boolean supported;
        Vertex(String name, int state) { this.name = name; this.state = state; }
    }

    // All seed blocks come from one signed prior and the same disjoint sets of scores.
    // Only the selected edges, transmitted signs and node states can change across seeds.
    private static final class Prior {
        private final Map<List<String>, Integer> signs = new HashMap<>();
        private final Set<String> inputs = new HashSet<>(), outputs = new HashSet<>();

        void check(CSVRecord row, CausalLayers graph) throws IOException {
            String from = row.get("source"), to = row.get("target");
            int sign = (int)number(field(row,"edge_type"),"edge_type");
            Integer previous = signs.putIfAbsent(List.of(from,to),sign);
            if (previous != null && previous != sign)
                throw graph.error("Changed interaction sign for a directed pair");
            if (from.equals("_pert_c0")) {
                if (outputs.contains(to)) throw graph.error("Overlapping input and output");
                inputs.add(to);
            }
            if (to.equals("_meas_c0")) {
                if (inputs.contains(from)) throw graph.error("Overlapping input and output");
                outputs.add(from);
            }
        }
    }

    private final int seed;
    private final Map<String,Vertex> vertices = new LinkedHashMap<>();

    CausalLayers(int seed) { this.seed = seed; }

    static int run(String[] args, PrintStream out, PrintStream err) {
        var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), Set.of("fits","out"));
        return VariantScoreAnalysis.execute("causal-fit","layers",opts,out,err,(dir,meta,warnings) -> {
            Pin fits = input(opts,"fits");
            meta.put("fits_sha256", fits.sha256());
            try (var rows = open(fits.path(), "seed","source","target","source_pred_val",
                    "target_pred_val","edge_type","edge_pred_val");
                 var report = output(dir)) {
                var graph = new CausalLayers(0);
                var prior = new Prior();
                var pairs = new HashSet<List<String>>();
                for (var row : rows) {
                    String id = field(row,"seed");
                    if (!id.equals(Integer.toString(graph.seed))) {
                        if (graph.seed == 99 || !id.equals(Integer.toString(graph.seed + 1)))
                            throw new IOException("Supply consecutive seed blocks 0 through 99 in fits.tsv");
                        graph.write(report);
                        graph = new CausalLayers(graph.seed + 1);
                        pairs.clear();
                    }
                    double signal = number(field(row,"edge_pred_val"),"edge_pred_val");
                    // Difference of two binary values, each with a 1e-5 residual budget.
                    if (Math.abs(Math.abs(signal) - 1) > 2e-5)
                        throw graph.error("Expected an exported activation or inhibition");
                    CausalSignals.verifyRow(row,graph.seed,signal,pairs);
                    graph.add(row);
                    prior.check(row,graph);
                }
                if (graph.seed != 99) throw new IOException("Incomplete fits.tsv. Supply all 100 ordered seeds");
                graph.write(report);
            }
            fits.check();
            meta.put("seeds",100);
            meta.put("signal_layers_verified",true);
            warnings.add("Exported signals only. Private flow variables, scores, objectives and optimality "
                    + "cannot be checked here. Use causal-fit run with the original inputs for solver replay.");
        });
    }

    static TableWriter output(Path dir) throws IOException {
        return VariantScoreAnalysis.output(dir, "signal-layers.tsv",
                "seed","node","state","layer","incoming","outgoing","artificial");
    }

    private Vertex vertex(String name, double prediction) throws IOException {
        if (name.isEmpty()) return null;
        int state = (int)Math.rint(prediction);
        Vertex v = vertices.get(name);
        if (v == null) {
            if (!ARTIFICIAL.contains(name)) CausalFitCli.node(name);
            vertices.put(name, v = new Vertex(name,state));
        } else if (v.state != state) {
            throw error("Inconsistent signed state for a repeated node");
        }
        return v;
    }

    // Use only the rows already checked against the selected signals, never the prior or flow indicators.
    void add(CSVRecord row) throws IOException {
        String from = row.get("source"), to = row.get("target");
        Vertex a = vertex(from,number(field(row,"source_pred_val"),"source_pred_val"));
        Vertex b = vertex(to,number(field(row,"target_pred_val"),"target_pred_val"));
        int signal = (int)Math.rint(number(field(row,"edge_pred_val"),"edge_pred_val"));
        if (b != null && signal == b.state) b.supported = true;
        // The open boundaries have no layer variable on one side.
        if (a == null || b == null) return;
        if (from.equals("_t") || to.equals("_s")
                || (from.equals("_s") != to.equals("_pert_c0"))
                || (to.equals("_t") != from.equals("_meas_c0"))
                || (from.equals("_pert_c0") && to.equals("_meas_c0"))
                || ((from.equals("_s") || to.equals("_t")) && signal != 1))
            throw error("Unexpected artificial signal link");
        a.next.add(b);
        b.incoming++;
    }

    void write(TableWriter report) throws IOException {
        for (String required : List.of("_s","_pert_c0","_meas_c0")) {
            Vertex v = vertices.get(required);
            if (v == null || v.state != 1) throw error("Missing active " + required + " in the full export");
        }
        // Kahn's algorithm with longest-path distances. A node can have multiple
        // predecessors. Its last predecessor need not determine its depth.
        var ready = new ArrayDeque<Vertex>();
        for (var v : vertices.values()) {
            if (v.state != 0 && !v.supported) throw error("Missing incoming signal of the required sign");
            v.pending = v.incoming;
            if (v.pending == 0) ready.add(v);
        }
        int visited = 0;
        while (!ready.isEmpty()) {
            Vertex v = ready.remove();
            visited++;
            for (Vertex child : v.next) {
                child.layer = Math.max(child.layer, v.layer + 1);
                if (--child.pending == 0) ready.add(child);
            }
        }
        if (visited != vertices.size()) throw error("Directed cycle in selected signals");
        for (var v : vertices.values())
            report.printRecord(seed,v.name,v.state,v.layer,v.incoming,v.next.size(),ARTIFICIAL.contains(v.name));
    }

    private IOException error(String message) {
        return new IOException(message + " at seed " + seed
                + ". Check the unfiltered fit and pinned solver. Keep the seed blocks separate");
    }
}
