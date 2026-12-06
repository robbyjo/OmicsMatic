/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;

/** ggraph 2.1.0 short edge data, StatEdgeLink and the noncircular StatEdgeArc cubic. */
final class GgraphNativePaths {
    private GgraphNativePaths() { }

    static Map<String,Object> write(GgraphNative.Graph graph, Map<String,String> opts, Path products) throws IOException {
        String geom = opts.getOrDefault("geometry","link");
        boolean arc = geom.equals("arc"), segment = geom.equals("link0");
        if (!arc && !segment && !geom.equals("link")) throw new IllegalArgumentException("Choose --geometry link, link0 or arc.");
        if (!arc && (opts.containsKey("strength") || opts.containsKey("fold")))
            throw new IllegalArgumentException("--strength and --fold apply to arcs.");
        if (segment && opts.containsKey("points")) throw new IllegalArgumentException("link0 supplies exactly two endpoints.");
        int points = segment ? 2 : FollowupSupport.integer(opts,"points",100,2,Integer.MAX_VALUE);
        double strength = FollowupSupport.number(opts,"strength",1);
        String foldArg = opts.getOrDefault("fold","false");
        if (!foldArg.equals("true") && !foldArg.equals("false")) throw new IllegalArgumentException("Use --fold true or false.");
        boolean fold = Boolean.parseBoolean(foldArg);
        double[] x = coordinate(graph.nodes(),"x"), y = coordinate(graph.nodes(),"y");
        GgraphNative.Table nodes = GgraphNative.withCoordinates(graph.nodes(),x,y);
        nodes.write(products.resolve("nodes.tsv"));
        writeShortEdges(graph,nodes,products.resolve("edges.tsv"));
        Widths widths = new Widths(graph, opts, x,y,segment);
        int drawn = 0;
        try (BufferedWriter paths = Files.newBufferedWriter(products.resolve("paths.tsv"));
             BufferedWriter controls = arc ? Files.newBufferedWriter(products.resolve("control-points.tsv")) : null) {
            paths.write("edge.id\tpoint\tindex\tx\ty\tedge_width\n");
            if (controls != null) controls.write("edge.id\tcontrol\tx\ty\n");
            for (int i = 0; i < graph.from().length; i++) {
                int a = graph.from()[i], b = graph.to()[i];
                if (!segment && coincident(x,y,a,b)) continue;
                double[] cx = {x[a],0,0,x[b]}, cy = {y[a],0,0,y[b]};
                if (arc) {
                    arcControls(cx,cy,strength,fold);
                    for (int j = 0; j < cx.length; j++) {
                        FollowupSupport.row(controls,new String[]{Integer.toString(i+1),Integer.toString(j+1),Double.toString(cx[j]),Double.toString(cy[j])});
                    }
                }
                double step = 1.0/(points-1);
                String edgeId = Integer.toString(i+1), width = rNumber(widths.map(i));
                for (int j = 0; j < points; j++) {
                    boolean end = j == points-1;
                    double t = end ? 1 : j*step;
                    double px = arc ? cubic(cx,t) : linear(cx[0],cx[3],j,points);
                    double py = arc ? cubic(cy,t) : linear(cy[0],cy[3],j,points);
                    FollowupSupport.row(paths,new String[]{edgeId,Integer.toString(j+1),Double.toString(t),Double.toString(px),Double.toString(py),width});
                }
                drawn++;
            }
        }
        return Map.of("geometry",geom,"vertices",x.length,"edges",graph.from().length,"path_edges",drawn,
            "removed_coincident_edges",graph.from().length-drawn,"path_points",(long)drawn*points);
    }

    private static double[] coordinate(GgraphNative.Table nodes,String name) {
        int col = nodes.column(name);
        double[] values = new double[nodes.rows().size()];
        for (int i = 0; i < values.length; i++) values[i] = FollowupSupport.finite(nodes.rows().get(i)[col],name);
        return values;
    }

    private static void writeShortEdges(GgraphNative.Graph graph,GgraphNative.Table nodes,Path file) throws IOException {
        List<String> header = new ArrayList<>(List.of("from","to"));
        int[] attrs = java.util.stream.IntStream.range(0,graph.edges().columns().size())
            .filter(i -> !header.contains(graph.edges().columns().get(i))).toArray();
        for (int i : attrs) header.add(graph.edges().columns().get(i));
        header.addAll(List.of("x","y","xend","yend"));
        for (String prefix : List.of("node1.","node2.")) for (String col : nodes.columns()) header.add(prefix+col);
        header.add("edge.id");
        if (new HashSet<>(header).size() != header.size())
            throw new IllegalArgumentException("Rename edge attributes colliding with generated coordinates, node1.*, node2.* or edge.id.");
        try (var out = Files.newBufferedWriter(file)) {
            FollowupSupport.row(out,header.toArray(String[]::new));
            for (int i = 0; i < graph.from().length; i++) {
                int from = graph.from()[i], to = graph.to()[i];
                String[] a = nodes.rows().get(from), b = nodes.rows().get(to);
                List<String> row = new ArrayList<>(header.size());
                row.add(Integer.toString(from+1)); row.add(Integer.toString(to+1));
                for (int j : attrs) row.add(graph.edges().rows().get(i)[j]);
                row.addAll(List.of(a[1],a[2],b[1],b[2]));
                row.addAll(Arrays.asList(a)); row.addAll(Arrays.asList(b));
                row.add(Integer.toString(i+1));
                FollowupSupport.row(out,row.toArray(String[]::new));
            }
        }
    }

    private static boolean coincident(double[] x,double[] y,int a,int b) { return x[a] == x[b] && y[a] == y[b]; }

    private static void arcControls(double[] x,double[] y,double strength,boolean fold) {
        double dx = x[3]-x[0], dy = y[3]-y[0];
        double half = Math.sqrt(dx*dx+dy*dy)/2, angle = Math.atan2(dy,dx), bend = -strength*(Math.PI/2);
        double start = angle-bend, end = angle-Math.PI+bend;
        x[1] = x[0]+Math.cos(start)*half; y[1] = y[0]+Math.sin(start)*half;
        x[2] = x[3]+Math.cos(end)*half; y[2] = y[3]+Math.sin(end)*half;
        if (fold) {
            y[1] = Math.abs(y[1])*Math.signum(strength);
            y[2] = Math.abs(y[2])*Math.signum(strength);
        }
    }

    private static double linear(double a,double b,int point,int n) {
        return point == n-1 ? b : a + point*((b-a)/(n-1));
    }

    private static double cubic(double[] v,double t) {
        if (t == 1) return v[3];
        double u = 1-t, u2 = u*u, t2 = t*t;
        return v[0]*(u2*u)+3*v[1]*u2*t+3*v[2]*u*t2+v[3]*(t2*t);
    }

    private static String rNumber(double x) {
        if (Double.isNaN(x)) return "NA";
        if (Double.isInfinite(x)) return x > 0 ? "Inf" : "-Inf";
        return Double.toString(x);
    }

    private static double width(String s) {
        return switch (s) {
            case "", "NA", "NaN" -> Double.NaN;
            case "Inf", "+Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(s);
        };
    }

    private static boolean zeroRange(double a,double b) {
        if (a == b) return true;
        double denom = Math.min(Math.abs(a),Math.abs(b));
        return denom > 0 && Math.abs((a-b)/denom) < 1000*Math.ulp(1.0);
    }

    private static final class Widths {
        private final double lo, hi;
        private final double[] values;
        private double min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;
        Widths(GgraphNative.Graph graph,Map<String,String> opts,double[] x,double[] y,boolean segment) {
            lo = FollowupSupport.number(opts,"width-min",1);
            hi = FollowupSupport.number(opts,"width-max",6);
            if (!opts.containsKey("width-column")) {
                if (opts.containsKey("width-min") || opts.containsKey("width-max"))
                    throw new IllegalArgumentException("Supply --width-column to train a mapped width range.");
                values = null;
                return;
            }
            int col = graph.edges().column(FollowupSupport.required(opts,"width-column"));
            values = new double[graph.from().length];
            for (int i = 0; i < values.length; i++) {
                values[i] = width(graph.edges().rows().get(i)[col]);
                if (!Double.isFinite(values[i]) || (!segment && coincident(x,y,graph.from()[i],graph.to()[i]))) continue;
                min = Math.min(min,values[i]); max = Math.max(max,values[i]);
            }
        }

        double map(int i) {
            if (values == null) return 0.5;
            if (Double.isNaN(values[i])) return Double.NaN;
            if (zeroRange(min,max) || zeroRange(lo,hi)) return (lo+hi)/2;
            return (values[i]-min)/(max-min)*(hi-lo)+lo;
        }
    }
}
