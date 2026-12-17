/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Two-dimensional ForceAtlas2 for precomputed human single-cell neighbor graphs. */
final class ForceAtlas2Cli {
    private ForceAtlas2Cli() {}

    private static final String HELP = """
            forceatlas2 embed --cells PCS.tsv --edges GRAPH.tsv [--iterations 500] --out NEW
              Cells require cell, pc1, pc2. Use both principal components as initial coordinates.
              Edges require source, target, weight. Supply each undirected pair once.
              Uses the Scanpy FA layout settings on a prepared weighted graph.
              Embeddings show graph geometry. They do not assign pseudotime.
              SKIP3. Restore missing files. FAIL2. Check graph, weights and initial coordinates.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("embed")) throw new IllegalArgumentException("Choose embed");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("cells","edges","iterations","out"));
            return VariantScoreAnalysis.execute("forceatlas2","embed",opts,out,err,(dir,m,w) -> {
                Pin cells = input(opts,"cells"), edges = input(opts,"edges");
                int iterations = FollowupSupport.integer(opts,"iterations",500,1,1_000_000);
                var embedding = read(cells.path(),edges.path(),w);
                m.put("cells_sha256",cells.sha256());
                m.put("edges_sha256",edges.sha256());
                m.put("cells",embedding.nodes.length);
                m.put("edges",embedding.edges.length);
                m.put("iterations",iterations);
                m.put("theta",1.2);
                m.put("scaling_ratio",2.0);
                m.put("gravity",1.0);
                m.put("edge_weight_influence",1.0);
                m.put("jitter_tolerance",1.0);
                embedding.optimize(iterations);
                try (var table = output(dir,"embedding.tsv","cell","FA1","FA2")) {
                    for (Node n : embedding.nodes) table.printRecord(n.id,n.x,n.y);
                }
                cells.check();
                edges.check();
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See forceatlas2 --help.");
            return 2;
        }
    }

    private static final class Node {
        final String id;
        double x, y, dx, dy, previousX, previousY, swing;
        double mass = 1;
        Node(String id, double x, double y) {
            this.id = id;
            this.x = x;
            this.y = y;
        }
    }

    private record Edge(int source, int target, double weight) {}

    private static Embedding read(Path pcs, Path graph, List<String> warnings) throws IOException {
        var nodes = new ArrayList<Node>();
        var ids = new HashMap<String,Integer>();
        try (var rows = open(pcs,"cell","pc1","pc2")) {
            for (var r : rows) {
                String id = field(r,"cell");
                if (ids.putIfAbsent(id,nodes.size()) != null) throw new IOException("Duplicate cell " + id);
                nodes.add(new Node(id,number(field(r,"pc1"),"pc1"),number(field(r,"pc2"),"pc2")));
            }
        }
        if (nodes.size()<2) throw new IOException("Supply at least two cells");
        var edges = new ArrayList<Edge>();
        try (var rows = open(graph,"source","target","weight")) {
            for (var r : rows) {
                Integer a = ids.get(field(r,"source")), b = ids.get(field(r,"target"));
                if (a == null || b == null) throw new IOException("Unknown cell in edge row " + r.getRecordNumber());
                double weight = number(field(r,"weight"),"weight");
                if (a.equals(b) || weight <= 0)
                    throw new IOException("Require distinct endpoints and positive weight in edge row " + r.getRecordNumber());
                edges.add(new Edge(Math.min(a,b),Math.max(a,b),weight));
                nodes.get(a).mass++;
                nodes.get(b).mass++;
            }
        }
        if (edges.isEmpty()) throw new IOException("Supply a nonempty weighted neighbor graph");
        // Match the upper triangle of a symmetric adjacency matrix in row-major order.
        edges.sort(Comparator.comparingInt(Edge::source).thenComparingInt(Edge::target));
        for (int i=1; i<edges.size(); i++) {
            Edge a = edges.get(i-1), b = edges.get(i);
            if (a.source == b.source && a.target == b.target)
                throw new IOException("Supply each undirected edge once. Duplicate between "
                        + nodes.get(a.source).id + " and " + nodes.get(a.target).id);
        }
        long isolated = nodes.stream().filter(n -> n.mass == 1).count();
        if (isolated > 0)
            warnings.add("Kept " + isolated + " isolated cells. Their positions reflect only gravity and repulsion.");
        return new Embedding(nodes.toArray(Node[]::new),edges.toArray(Edge[]::new));
    }

    private static double norm(double x, double y) {
        return Math.sqrt(x*x + y*y);
    }

    private record Embedding(Node[] nodes, Edge[] edges) {
        void optimize(int iterations) throws IOException {
            var tree = new Tree(nodes.length);
            double speed = 1, efficiency = 1;
            double jitter = .05 * Math.sqrt(nodes.length);
            for (int step=1; step<=iterations; step++) {
                for (Node n : nodes) {
                    n.previousX = n.dx;
                    n.previousY = n.dy;
                    n.dx = n.dy = 0;
                }
                tree.repel(nodes);
                for (Node n : nodes) {
                    double r = norm(n.x,n.y);
                    if (r > 0) {
                        double f = n.mass/r;
                        n.dx -= n.x*f;
                        n.dy -= n.y*f;
                    }
                }
                for (Edge e : edges) {
                    Node a = nodes[e.source], b = nodes[e.target];
                    double fx = (b.x-a.x)*e.weight, fy = (b.y-a.y)*e.weight;
                    a.dx += fx;
                    a.dy += fy;
                    b.dx -= fx;
                    b.dy -= fy;
                }
                double swing = 0, traction = 0;
                for (Node n : nodes) {
                    n.swing = n.mass * norm(n.previousX-n.dx,n.previousY-n.dy);
                    swing += n.swing;
                    traction += .5*n.mass * norm(n.previousX+n.dx,n.previousY+n.dy);
                }
                if (traction == 0 || !Double.isFinite(swing) || !Double.isFinite(traction))
                    throw new IOException("Undefined layout dynamics at iteration " + step
                            + ". Check for collapsed initial coordinates or extreme weights");
                double tolerance = Math.max(Math.sqrt(jitter),Math.min(10,jitter*traction/((double)nodes.length*nodes.length)));
                if (swing/traction > 2) {
                    if (efficiency > .05) efficiency *= .5;
                    tolerance = Math.max(tolerance,1);
                }
                double target = swing == 0 ? Double.POSITIVE_INFINITY : tolerance*efficiency*traction/swing;
                if (swing > tolerance*traction) {
                    if (efficiency > .05) efficiency *= .7;
                } else if (speed < 1000) efficiency *= 1.3;
                speed += Math.min(target-speed,.5*speed);
                for (Node n : nodes) {
                    double scale = speed/(1 + Math.sqrt(speed*n.swing));
                    n.x += n.dx*scale;
                    n.y += n.dy*scale;
                    if (!Double.isFinite(n.x) || !Double.isFinite(n.y))
                        throw new IOException("Nonfinite coordinates at iteration " + step + ". Check scaling");
                }
            }
        }
    }

    /**
     * Flat Barnes-Hut tree in depth-first order. A visited region can skip directly
     * past all of its descendants. Each non-leaf has at least two children.
     */
    private static final class Tree {
        private static final int MAX_DEPTH = 128;
        final int[] after;
        final double[] mass, cx, cy, diameter;
        final Node[] leaf, order, scratch;
        final int[][] ends = new int[MAX_DEPTH][4];
        int used;

        Tree(int n) {
            int size = Math.multiplyExact(2,n)-1;
            after = new int[size];
            mass = new double[size];
            cx = new double[size];
            cy = new double[size];
            diameter = new double[size];
            leaf = new Node[size];
            order = new Node[n];
            scratch = new Node[n];
        }

        void repel(Node[] nodes) throws IOException {
            used = 0;
            System.arraycopy(nodes,0,order,0,nodes.length);
            build(0,nodes.length,0);
            for (Node n : nodes) {
                for (int i=0; i<used; ) {
                    Node other = leaf[i];
                    double x = n.x-cx[i], y = n.y-cy[i], d2 = x*x+y*y;
                    if (other == null && 1.2*Math.sqrt(d2) <= diameter[i]) {
                        i++;
                        continue;
                    }
                    if (d2 > 0) {
                        double factor = 2*n.mass*mass[i]/d2;
                        double fx = x*factor, fy = y*factor;
                        n.dx += fx;
                        n.dy += fy;
                        // fa2 0.3.5 updates both endpoints on *each* leaf visit.
                        // An approximated region contributes to the query node alone.
                        if (other != null) {
                            other.dx -= fx;
                            other.dy -= fy;
                        }
                    }
                    i = after[i];
                }
            }
        }

        private static int quadrant(Node n, double x, double y) {
            return (n.x < x ? 0 : 2) + (n.y < y ? 0 : 1);
        }

        private void build(int begin, int end, int depth) throws IOException {
            int i = used++;
            if (end-begin == 1) {
                Node n = order[begin];
                leaf[i] = n;
                mass[i] = n.mass;
                cx[i] = n.x;
                cy[i] = n.y;
                after[i] = used;
                return;
            }
            if (depth >= MAX_DEPTH)
                throw new IOException("Extreme spatial imbalance. Check coordinate scales before fitting.");
            leaf[i] = null;
            double sx = 0, sy = 0, total = 0;
            for (int j=begin; j<end; j++) {
                Node n = order[j];
                total += n.mass;
                sx += n.mass*n.x;
                sy += n.mass*n.y;
            }
            mass[i] = total;
            double x = cx[i] = sx/total, y = cy[i] = sy/total;
            double extent = 0;
            int[] bounds = ends[depth];
            Arrays.fill(bounds,0);
            for (int j=begin; j<end; j++) {
                Node n = order[j];
                extent = Math.max(extent,norm(x-n.x,y-n.y));
                bounds[quadrant(n,x,y)]++;
            }
            if (!Double.isFinite(2*extent)) throw new IOException("Extreme PC coordinates. Check scaling");
            diameter[i] = 2*extent;
            // Stable partition keeps the input order within each quadrant.
            int pos = begin;
            for (int q=0; q<4; q++) {
                int count = bounds[q];
                bounds[q] = pos;
                pos += count;
            }
            for (int j=begin; j<end; j++) {
                Node n = order[j];
                scratch[bounds[quadrant(n,x,y)]++] = n;
            }
            System.arraycopy(scratch,begin,order,begin,end-begin);
            int from = begin;
            for (int to : bounds) {
                if (to-from == end-begin) { // unsplittable group, including coincident positions
                    for (int j=begin; j<end; j++) build(j,j+1,depth+1);
                } else if (to > from) build(from,to,depth+1);
                from = to;
            }
            after[i] = used;
        }
    }
}
