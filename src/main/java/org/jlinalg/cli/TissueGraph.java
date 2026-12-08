/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

final class TissueGraph {
    record Edge(int to, double weight, double distance) {}
    record Graph(List<List<Edge>> rows, double radius, int ties) {}
    private TissueGraph() {}

    static Graph read(Path graph, List<String> cells) throws IOException {
        var ids=TissueTables.index(cells);
        var rows=empty(cells.size());
        try (var table=new NumbatTable(graph, "cell_id","neighbor","weight")) {
            for (var r=table.next(); r!=null; r=table.next()) {
                Integer i=ids.get(r.get("cell_id")), j=ids.get(r.get("neighbor"));
                if (i==null || j==null) throw new IOException("Unknown cell identity in graph at row "+r.getRecordNumber());
                double w=NumbatTable.numeric(r.get("weight"),"weight",false);
                if (w<0) throw new IOException("Graph connectivity weights must be nonnegative");
                if (w!=0) rows.get(i).add(new Edge(j,w,Double.NaN));
            }
        }
        for (int i=0; i<rows.size(); i++) {
            var seen=new HashSet<Integer>(); rows.get(i).sort(Comparator.comparingInt(Edge::to));
            for (Edge edge:rows.get(i)) if (!seen.add(edge.to)) throw new IOException("Duplicate directed edge for "+cells.get(i));
            if (!seen.contains(i)) throw new IOException("Missing self-edge for "+cells.get(i)+". Supply the original graph with its diagonal");
        }
        return new Graph(rows,Double.NaN,0);
    }

    private static List<List<Edge>> empty(int n) {
        List<List<Edge>> rows=new ArrayList<>(n);
        for (int i=0;i<n;i++) rows.add(new ArrayList<>());
        return rows;
    }

    static Graph build(double[][] xy, int k, String method, double requestedRadius) throws IOException {
        int n=xy.length;
        if (k<1 || k>=n) throw new IOException("--neighbors must be positive and smaller than the number of cells");
        if (!Set.of("fixed_radius","fixed").contains(method)) throw new IOException("Choose fixed_radius, fixed, or supply an existing --graph");
        if (!Double.isNaN(requestedRadius) && (requestedRadius<0 || !Double.isFinite(requestedRadius) || method.equals("fixed")))
            throw new IOException("A nonnegative --radius applies only to fixed_radius");

        for (int i=0;i<n;i++) {
            for (double coord:xy[i]) if (!Double.isFinite(coord)) throw new IOException("Spatial coordinates must be finite");
        }
        var tree=new TissueSpatialIndex(xy);
        var rows=empty(n);
        double[] distances=new double[Math.multiplyExact(n,k)];
        int used=0, ties=0;
        for (int i=0; i<n; i++) {
            var nearest=tree.neighbors(i,k);
            if (nearest.tied()) ties++;
            for (var e:nearest.entries()) {
                // Squidpy 1.2.3 uses neighbor indices as CSR rows and query cells as columns.
                rows.get(e.to).add(new Edge(i,1,e.distance));
                if (e.distance>0) distances[used++]=e.distance;
            }
            rows.get(i).add(new Edge(i,1,0));
        }
        double radius=requestedRadius;
        if (method.equals("fixed_radius") && Double.isNaN(radius)) {
            if (used==0) throw new IOException("Cannot infer a radius from all-zero spatial distances. Supply --radius explicitly");
            distances=Arrays.copyOf(distances,used); Arrays.sort(distances);
            double q3=TissueTables.quantile(distances,.75), q1=TissueTables.quantile(distances,.25);
            radius=q3+1.5*(q3-q1);
        }
        final double limit=radius;
        for (var row:rows) {
            if (Double.isFinite(limit)) row.removeIf(e->e.distance>limit);
            row.sort(Comparator.comparingInt(Edge::to));
        }
        return new Graph(rows,radius,ties);
    }

}
