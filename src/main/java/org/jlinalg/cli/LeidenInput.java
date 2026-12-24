/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.jlinalg.embedding.Leiden.Edge;
import static org.jlinalg.cli.FollowupSupport.*;

/** The same simple undirected graph conventions as the cell-embed Python worker. */
record LeidenInput(List<String> ids, Edge[] edges) {
    private static final CSVFormat TSV = CSVFormat.TDF.builder()
            .setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false).get();

    static LeidenInput read(Map<String,String> o, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        boolean supplied = o.containsKey("graph") || o.containsKey("nodes");
        if (supplied && (o.containsKey("matrix") || o.containsKey("neighbors")
                || !o.containsKey("graph") || !o.containsKey("nodes")))
            throw new IOException("Use --nodes and --graph together, or supply --matrix with optional --neighbors");
        var pins = new TreeMap<String,AnalysisFileSupport.Pin>();
        for (String name : supplied ? List.of("nodes","graph") : List.of("matrix")) {
            var pin = AnalysisFileSupport.input(o,name);
            if (Files.size(pin.path()) > 128L*1024*1024)
                throw new IOException("Use tables of at most 128 MiB each");
            pins.put(name,pin);
        }
        var matrix = new ArrayList<double[]>();
        var ids = new ArrayList<String>();
        var index = new HashMap<String,Integer>();
        Path source = pins.get(supplied ? "nodes" : "matrix").path();
        try (var table = AnalysisFileSupport.open(source,TSV,"obs_id")) {
            var columns = table.getHeaderNames();
            if (!columns.get(0).equals("obs_id") || supplied != (columns.size() == 1)
                    || columns.stream().anyMatch(String::isBlank))
                throw new IOException("Nodes need only obs_id. For --matrix follow obs_id with numeric axes");
            for (var row : table) {
                String id = AnalysisFileSupport.field(row,"obs_id");
                if (index.put(id,ids.size()) != null) throw new IOException("Duplicate obs_id " + id);
                ids.add(id);
                if (ids.size() > 100000) throw new IOException("Limit graph input to 100000 observations");
                if (!supplied) {
                    double[] x = new double[columns.size()-1];
                    for (int j = 0; j < x.length; j++)
                        x[j] = AnalysisFileSupport.number(row.get(j+1),columns.get(j+1));
                    matrix.add(x);
                }
            }
        }
        if (ids.size() < 2) throw new IOException("Supply at least two observations");
        var edges = new TreeMap<Long,Double>();
        if (supplied) {
            try (var table = AnalysisFileSupport.open(pins.get("graph").path(),TSV,"source","target","weight")) {
                if (!table.getHeaderNames().equals(List.of("source","target","weight")))
                    throw new IOException("Supply source, target and weight columns in that order");
                for (var row : table) {
                    Integer a = index.get(AnalysisFileSupport.field(row,"source"));
                    Integer b = index.get(AnalysisFileSupport.field(row,"target"));
                    if (a == null || b == null || a.equals(b))
                        throw new IOException("Supply distinct endpoints from the node table");
                    double weight = AnalysisFileSupport.number(row.get(2),"weight");
                    if (!(weight > 0) || edges.put(key(a,b),weight) != null)
                        throw new IOException("Require positive weights and one row per undirected pair");
                    if (edges.size() > 1000000) throw new IOException("Limit graph input to one million edges");
                }
            }
        } else {
            int k = integer(o,"neighbors",15,2,Math.min(200,ids.size()-1));
            gaussian(matrix.toArray(double[][]::new),k,edges,manifest,warnings);
        }
        if (edges.isEmpty()) throw new IOException("Supply at least one edge");
        for (var e : pins.entrySet()) {
            var pin = e.getValue();
            pin.check();
            if (!pin.sha256().equals(hash(pin.path()))) throw new IOException("Input changed during graph construction");
            manifest.put(e.getKey()+"_sha256",pin.sha256());
        }
        Edge[] pairs = new Edge[edges.size()];
        int at = 0;
        for (var e : edges.entrySet()) {
            long key = e.getKey();
            pairs[at++] = new Edge((int)(key >>> 32),(int)key,e.getValue());
        }
        return new LeidenInput(ids,pairs);
    }

    private static long key(int a, int b) {
        return ((long)Math.min(a,b) << 32) | Math.max(a,b);
    }

    private static void gaussian(double[][] x, int k, Map<Long,Double> edges,
                                 Map<String,Object> manifest, List<String> warnings) throws IOException {
        int n = x.length;
        if ((long)n*(n-1)/2 > 200000000L/x[0].length || (long)n*k > 2000000)
            throw new IOException("Exact search too large. Supply a prepared graph with --nodes and --graph");
        var nn = ScanpyNeighbors.searchNonSelf(x,k,"euclidean",warnings);
        double[] d = new double[n*k];
        int size = 0;
        for (var row : nn.distances()) for (double v : row) if (v > 0) d[size++] = v;
        Arrays.sort(d,0,size);
        double scale = size == 0 ? 1 : d[(size-1)/2] + (d[size/2]-d[(size-1)/2])/2;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < k; j++) {
                double z = nn.distances()[i][j]/scale;
                edges.put(key(i,nn.indices()[i][j]),Math.max(Double.MIN_NORMAL,Math.exp(-0.5*z*z)));
            }
        }
        manifest.put("weight_scale",scale);
        manifest.put("nonself_neighbors",k);
        manifest.put("graph_construction","exact Euclidean union with Gaussian weights");
    }
}
