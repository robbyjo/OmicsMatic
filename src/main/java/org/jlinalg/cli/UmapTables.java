/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.regex.Pattern;

/** Strict numeric UMAP tables and sparse, undirected fuzzy graphs in node order. */
final class UmapTables {
    private UmapTables() {}

    record Matrix(List<String> ids, List<String> columns, double[][] data) {}
    record Edges(int[] offsets, int[] columns, double[] weights) {}

    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    static String label(String s) throws IOException {
        if (s.isBlank() || s.indexOf('"') >= 0 || !s.equals(s.strip()) || s.indexOf('\uFFFD') >= 0)
            throw new IOException("Missing or invalid UMAP identifier or label");
        return s;
    }

    static String[] fields(String line, int width) throws IOException {
        String[] row = line.split("\t", -1);
        if (row.length != width) throw new IOException("Expected " + width + " tab-separated fields");
        return row;
    }

    static double number(String s) throws IOException {
        if (!NUMBER.matcher(s).matches()) throw new IOException("Expected a finite decimal value");
        double x = Double.parseDouble(s);
        if (!Float.isFinite((float)x)) throw new IOException("Value outside finite UMAP float32 range");
        return x;
    }

    private static double[] values(String[] row) throws IOException {
        double[] result = new double[row.length - 1];
        for (int j = 1; j < row.length; j++) result[j-1] = number(row[j]);
        return result;
    }

    static Matrix matrix(Path file) throws IOException {
        return matrix(file, false);
    }

    static Matrix matrix(Path file, boolean precomputed) throws IOException {
        return matrix(file, precomputed, null);
    }

    static Matrix matrix(Path file, boolean precomputed, List<String> queryColumns) throws IOException {
        try (BufferedReader in = FollowupSupport.textReader(file)) {
            String header = in.readLine();
            if (header == null) throw new IOException("Empty UMAP matrix");
            String[] names = header.split("\t", -1);
            if (names.length < 2 || !(names[0].equals("obs_id") || names[0].equals("cell")))
                throw new IOException("Expected obs_id or cell followed by numeric feature columns");
            int columns = names.length - 1;
            var columnsList = List.copyOf(List.of(names).subList(1, names.length));
            if (queryColumns != null && !queryColumns.equals(columnsList))
                throw new IOException("Query columns must match the reference names and order");
            if (precomputed && queryColumns == null && (long)columns * columns > 16_000_000L)
                throw new IOException("Precomputed distances exceed 16 million cells. Supply --nodes and --graph");
            var seen = new HashSet<String>();
            for (int j = precomputed ? 1 : 0; j < names.length; j++)
                if (!seen.add(label(names[j]))) throw new IOException("Duplicate matrix column " + names[j]);
            seen.clear();
            var ids = new ArrayList<String>();
            var data = new ArrayList<double[]>();
            for (String line; (line = in.readLine()) != null;) {
                String[] row = fields(line, names.length);
                if (!seen.add(label(row[0]))) throw new IOException("Duplicate matrix ID " + row[0]);
                if (precomputed && (long)(ids.size()+1)*columns > 16_000_000L)
                    throw new IOException("Precomputed distances exceed 16 million cells");
                if (precomputed && queryColumns == null && (ids.size() >= columns || !names[ids.size()+1].equals(row[0])))
                    throw new IOException("Distance row IDs must match column IDs in order. Check row " + (ids.size()+1));
                ids.add(row[0]);
                data.add(values(row));
            }
            if (precomputed && queryColumns == null && ids.size() != columns)
                throw new IOException("Precomputed distances must be square. Supply a row for every column ID");
            if (ids.isEmpty() || queryColumns == null && ids.size() < 2)
                throw new IOException("Supply at least two reference observations or one query");
            return new Matrix(List.copyOf(ids), columnsList, data.toArray(double[][]::new));
        }
    }

    static List<String> nodes(Path file) throws IOException {
        try (BufferedReader in = FollowupSupport.textReader(file)) {
            String header = in.readLine();
            boolean bbknn = "cell\tbatch".equals(header);
            if (!bbknn && !"obs_id".equals(header))
                throw new IOException("Expected obs_id or BBKNN cell and batch columns");
            var ids = new ArrayList<String>();
            var seen = new HashSet<String>();
            for (String line; (line = in.readLine()) != null;) {
                String[] row = fields(line, bbknn ? 2 : 1);
                if (bbknn) label(row[1]);
                if (!seen.add(label(row[0]))) throw new IOException("Duplicate node ID " + row[0]);
                ids.add(row[0]);
            }
            if (ids.size() < 2) throw new IOException("UMAP needs at least two nodes");
            return List.copyOf(ids);
        }
    }

    private static Map<String, Integer> index(List<String> ids) throws IOException {
        var map = new HashMap<String, Integer>();
        for (int i = 0; i < ids.size(); i++)
            if (map.put(label(ids.get(i)), i) != null) throw new IOException("Duplicate observation ID");
        return map;
    }

    private static int lookup(Map<String, Integer> index, String id) throws IOException {
        Integer i = index.get(id);
        if (i == null) throw new IOException("Unknown observation ID " + id);
        return i;
    }

    static double[][] initial(Path file, List<String> ids, int dimensions) throws IOException {
        if (dimensions != 2 && dimensions != 3) throw new IOException("Expected two or three dimensions");
        String header = "obs_id\tUMAP1\tUMAP2" + (dimensions == 3 ? "\tUMAP3" : "");
        Map<String, Integer> positions = index(ids);
        double[][] result = new double[ids.size()][];
        try (BufferedReader in = FollowupSupport.textReader(file)) {
            if (!header.equals(in.readLine())) throw new IOException("Expected initial header " + header);
            for (String line; (line = in.readLine()) != null;) {
                String[] row = fields(line, dimensions + 1);
                int i = lookup(positions, row[0]);
                if (result[i] != null) throw new IOException("Duplicate initial ID " + row[0]);
                result[i] = values(row);
            }
        }
        for (int i = 0; i < result.length; i++)
            if (result[i] == null) throw new IOException("Missing initial coordinates for " + ids.get(i));
        return result;
    }

    record Ranked(List<String> ids, int[][] indices, double[][] distances) {}

    // Pass one fixes the query order and width. With all IDs known, the second
    // pass can resolve forward references without storing strings for each edge.
    static Ranked ranked(Path file) throws IOException {
        return ranked(file, null);
    }

    static Ranked ranked(Path file, List<String> reference) throws IOException {
        return ranked(file, reference, 2);
    }

    static Ranked ranked(Path file, List<String> reference, int minimumWidth) throws IOException {
        String header = "cell\trank\tneighbor\tdistance";
        var ids = new ArrayList<String>();
        int width = 0, rank = 0;
        try (BufferedReader in = FollowupSupport.textReader(file)) {
            if (!header.equals(in.readLine()))
                throw new IOException("Use the cell, rank, neighbor, distance columns from neighbors.tsv");
            for (String line; (line = in.readLine()) != null;) {
                String[] row = fields(line,4);
                if (ids.isEmpty() || !row[0].equals(ids.get(ids.size()-1))) {
                    if (ids.size() == 1) width = rank;
                    if (!ids.isEmpty() && rank != width)
                        throw new IOException("Supply equally many ranked neighbors for each cell");
                    ids.add(label(row[0]));
                    rank = 0;
                }
                if (!Integer.toString(++rank).equals(row[1]))
                    throw new IOException("Group by cell and number consecutive ranks from 1 for " + row[0]);
                if (ids.size() > 100_000 || rank >= 100_000 || (long)ids.size()*width > 10_000_000L)
                    throw new IOException("Reduce --knn to 100000 cells and 10 million nonself neighbors total");
            }
        }
        int n = ids.size();
        if (n == 1) width = rank;
        int vertices = reference == null ? n : reference.size();
        if (n < (reference == null ? 3 : 1) || width < minimumWidth || width >= vertices || rank != width)
            throw new IOException("Supply the same " + minimumWidth + " to reference count minus 1 neighbors per cell");
        var positions = index(ids);
        if (reference != null) positions = index(reference);
        int[][] indices = new int[n][width];
        double[][] distances = new double[n][width];
        try (BufferedReader in = FollowupSupport.textReader(file)) {
            if (!header.equals(in.readLine())) throw new IOException("Neighbor table changed while reading");
            for (int i = 0; i < n; i++) {
                for (int j = 0; j < width; j++) {
                    String line = in.readLine();
                    if (line == null) throw new IOException("Missing ranked neighbor row");
                    String[] row = fields(line,4);
                    if (!ids.get(i).equals(row[0]) || !Integer.toString(j+1).equals(row[1]))
                        throw new IOException("Neighbor order changed while reading");
                    indices[i][j] = lookup(positions,row[2]);
                    distances[i][j] = number(row[3]);
                }
            }
            if (in.readLine() != null) throw new IOException("Unexpected extra ranked neighbors");
        }
        return new Ranked(List.copyOf(ids),indices,distances);
    }

    static Edges graph(Path file, List<String> ids) throws IOException {
        int n = ids.size();
        var positions = index(ids);
        var rows = new ArrayList<TreeMap<Integer, Double>>(n);
        for (int i = 0; i < n; i++) rows.add(new TreeMap<>());
        try (BufferedReader in = FollowupSupport.textReader(file)) {
            String header = in.readLine();
            if ("source\ttarget\tweight".equals(header)) {
                for (String line; (line = in.readLine()) != null;) {
                    String[] edge = fields(line, 3);
                    add(rows, lookup(positions, edge[0]), lookup(positions, edge[1]), number(edge[2]), true);
                }
            } else {
                if (header == null || !header.matches("(?i)%%MatrixMarket\\s+matrix\\s+coordinate\\s+real\\s+(general|symmetric)\\s*"))
                    throw new IOException("Expected source, target and weight TSV or a real coordinate Matrix Market graph");
                boolean symmetric = header.stripTrailing().toLowerCase(java.util.Locale.ROOT).endsWith("symmetric");
                String[] size = marketRow(in);
                if (size == null || positive(size[0]) != n || positive(size[1]) != n)
                    throw new IOException("Matrix Market dimensions must match the node list");
                int count = positive(size[2]);
                for (int k = 0; k < count; k++) {
                    String[] edge = marketRow(in);
                    if (edge == null) throw new IOException("Missing Matrix Market entries");
                    int i = positive(edge[0]) - 1, j = positive(edge[1]) - 1;
                    if (i >= n || j >= n) throw new IOException("Matrix Market node outside 1.." + n);
                    add(rows, i, j, number(edge[2]), symmetric);
                }
                if (marketRow(in) != null) throw new IOException("Extra Matrix Market entries");
            }
        }
        int[] offsets = new int[n+1];
        for (int i = 0; i < n; i++) {
            if ((long)offsets[i] + rows.get(i).size() > Integer.MAX_VALUE - 8)
                throw new IOException("Graph exceeds CSR array capacity");
            offsets[i+1] = offsets[i] + rows.get(i).size();
        }
        if (offsets[n] == 0) throw new IOException("Empty UMAP graph");
        int[] columns = new int[offsets[n]];
        double[] weights = new double[columns.length];
        int at = 0;
        for (int i = 0; i < n; i++) {
            for (var edge : rows.get(i).entrySet()) {
                int j = edge.getKey();
                if (!edge.getValue().equals(rows.get(j).get(i)))
                    throw new IOException("Missing or unequal reverse edge for " + ids.get(i) + " and " + ids.get(j));
                columns[at] = j;
                weights[at++] = edge.getValue();
            }
        }
        return new Edges(offsets, columns, weights);
    }

    private static String[] marketRow(BufferedReader in) throws IOException {
        for (String line; (line = in.readLine()) != null;) {
            line = line.strip();
            if (line.startsWith("%") || line.isEmpty()) continue;
            String[] row = line.split("\\s+");
            if (row.length != 3) throw new IOException("Expected three Matrix Market fields");
            return row;
        }
        return null;
    }

    private static int positive(String field) throws IOException {
        try {
            int value = Integer.parseInt(field);
            if (value > 0) return value;
        } catch (NumberFormatException e) {
            throw new IOException("Malformed Matrix Market integer", e);
        }
        throw new IOException("Expected a positive Matrix Market index or count");
    }

    private static void add(List<TreeMap<Integer, Double>> rows, int i, int j, double weight,
                            boolean mirror) throws IOException {
        if (i == j) throw new IOException("Self edge in UMAP graph");
        if ((float)weight <= 0 || weight > 1) throw new IOException("Expected UMAP edge weight in (0,1]");
        if (rows.get(i).putIfAbsent(j, weight) != null) throw new IOException("Duplicate UMAP edge");
        if (mirror) rows.get(j).put(i, weight);
    }
}
