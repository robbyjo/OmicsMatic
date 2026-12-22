/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Match reductions by cell ID and read both neighbor searches. */
final class SeuratWnnInput {
    private static final Pattern DECIMAL = Pattern.compile("[-+0-9.eE]+");
    private SeuratWnnInput() {}

    private static String label(CSVRecord row, String name) throws IOException {
        String id = field(row,name);
        if (!id.strip().equals(id) || id.equals("NA") || id.chars().anyMatch(Character::isISOControl))
            throw new IOException("Invalid cell ID in " + name + " at row " + row.getRecordNumber());
        return id;
    }

    private static double numeric(CSVRecord row, String name) throws IOException {
        String s = field(row,name);
        if (!DECIMAL.matcher(s).matches()) throw new IOException("Expected a decimal for " + name);
        double v = number(s,name);
        if (v == 0 && new java.math.BigDecimal(s).signum() != 0)
            throw new IOException("Value below numeric range for " + name);
        return v;
    }

    static Map<String,double[]> read(Pin file, String dims, boolean l2) throws IOException {
        Map<String,double[]> result = new LinkedHashMap<>();
        try (var table = open(file.path(),"cell")) {
            List<String> names = table.getHeaderNames();
            if (!names.get(0).equals("cell")) throw new IOException("Start each embedding with cell");
            int first = 1, last = names.size()-1;
            if (dims != null) {
                String[] parts = dims.split(":",-1);
                if (parts.length != 2) throw new IOException("Use inclusive dimension ranges such as 2:50");
                first = positive(parts[0],"first dimension");
                last = positive(parts[1],"last dimension");
            }
            if (last >= names.size() || last <= first)
                throw new IOException("Select at least two available components from " + file.path());
            for (var row : table) {
                String id = label(row,"cell");
                double[] x = new double[last-first+1];
                double norm = 0;
                for (int j=first; j<=last; j++) {
                    double a = numeric(row,names.get(j));
                    x[j-first] = a;
                    if (l2) norm = Math.hypot(norm,a);
                }
                if (l2) {
                    if (norm == 0 || !Double.isFinite(norm)) throw new IOException("Invalid L2 norm for " + id);
                    for (int j=0; j<x.length; j++) x[j] /= norm;
                }
                if (result.put(id,x) != null) throw new IOException("Duplicate cell " + id);
            }
        }
        if (result.isEmpty()) throw new IOException("Empty embedding");
        return result;
    }

    record Ranks(int[][] within, int[][] candidates, double[] nearest) {
        Ranks(int n, int k, int range) {
            this(new int[n][k], new int[n][range-1], new double[n]);
        }
    }

    private record Hit(int id,double dist) {}

    // Retain only the nearest candidates. Break ties by the first file's cell order.
    static Ranks exact(double[][] x, int k, int range) throws IOException {
        Ranks ranks = new Ranks(x.length,k,range);
        var order = Comparator.comparingDouble(Hit::dist).thenComparingInt(Hit::id);
        var heap = new PriorityQueue<>(range,order.reversed());
        for (int i=0; i<x.length; i++) {
            for (int v=0; v<x.length; v++) if (v != i) {
                double d = SeuratWnn.distance(x[i],x[v]);
                if (d == 0) throw new IOException("Coincident cells at rows " + (i+1) + " and " + (v+1)
                        + ". Check dimensions and normalization.");
                if (heap.size() < range-1) heap.add(new Hit(v,d));
                else if (d < heap.element().dist) {
                    heap.remove();
                    heap.add(new Hit(v,d));
                }
            }
            ranks.within[i][0] = i;
            for (int r=range-1; r>0; r--) {
                Hit h = heap.remove();
                ranks.candidates[i][r-1] = h.id;
                if (r < k) ranks.within[i][r] = h.id;
                if (r == 1) ranks.nearest[i] = h.dist;
            }
        }
        return ranks;
    }

    private static int index(CSVRecord row, String key, Map<String,Integer> map) throws IOException {
        String id = label(row,key);
        Integer v = map.get(id);
        if (v == null) throw new IOException("Unknown " + key + " " + id);
        return v;
    }

    // Annoy uses float coordinates and returns float distances. Check against
    // the double-precision embedding without replacing supplied offsets.
    private static double tolerance(double d) { return 2e-6 * Math.max(1,d); }

    static Ranks imported(Pin pin, List<String> ids, double[][] x, int k, int range) throws IOException {
        Ranks ranks = new Ranks(x.length,k,range);
        Map<String,Integer> map = new HashMap<>();
        for (int i=0; i<x.length; i++) map.put(ids.get(i),i);
        int[] next = new int[x.length];
        try (var table = open(pin.path(),"cell","rank","weight_cell","weight_distance","candidate")) {
            for (var row : table) {
                int i = index(row,"cell",map);
                int r = positive(field(row,"rank"),"rank");
                if (r != ++next[i] || r > range)
                    throw new IOException("Require ranks 1 through range in order for " + ids.get(i));
                int v = index(row,"candidate",map);
                if ((r == 1) != (i == v)) throw new IOException("Expected self first in candidate column");
                if (r > 1) ranks.candidates[i][r-2] = v;
                if (r <= k) {
                    int w = index(row,"weight_cell",map);
                    double d = numeric(row,"weight_distance");
                    if ((r == 1) != (i == w) || (r == 1 ? d != 0 : d <= 0)
                            || Math.abs(SeuratWnn.distance(x[i],x[w])-d) > tolerance(d))
                        throw new IOException("Check weight neighbor, distance or normalization for " + ids.get(i));
                    ranks.within[i][r-1] = w;
                    if (r == 2) ranks.nearest[i] = d;
                } else if (!field(row,"weight_cell").equals("NA") || !field(row,"weight_distance").equals("NA"))
                    throw new IOException("Use NA in the weight columns beyond k");
            }
        }
        int[] seen = new int[x.length];
        for (int i=0; i<x.length; i++) {
            if (next[i] != range) throw new IOException("Incomplete search results for " + ids.get(i));
            checkOrder(ranks.within[i],i,x,seen,i+1,ids.get(i));
            checkOrder(ranks.candidates[i],i,x,seen,-i-1,ids.get(i));
        }
        return ranks;
    }

    private static void checkOrder(int[] row,int i,double[][] x,int[] seen,int tag,String id) throws IOException {
        double prior = 0;
        for (int v : row) {
            double d = SeuratWnn.distance(x[i],x[v]);
            if (seen[v] == tag || d + tolerance(d) < prior || (v != i && d == 0))
                throw new IOException("Duplicate or unordered neighbors for " + id);
            seen[v] = tag;
            prior = d;
        }
    }
}
