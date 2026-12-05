/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

/** Named, attributed data-frame graphs and labeled dense igraph 1.2.7 incidence matrices. */
final class IgraphConstructors {
    private IgraphConstructors() {}

    record Stats(long vertices, long edges, long isolates, List<String> warnings) {}
    private static final class Vertex {
        final String name;
        final long order;
        long in, out;
        boolean incident;
        Vertex(String name, long order) { this.name = name; this.order = order; }
    }
    private static final class Graph {
        final boolean directed, loops;
        final Writer edges;
        long edgeCount;
        Graph(boolean directed, boolean loops, Writer edges) {
            this.directed = directed; this.loops = loops; this.edges = edges;
        }
        void add(Vertex a, Vertex b, String attributes) throws IOException {
            if (!directed && a.order > b.order) { Vertex swap = a; a = b; b = swap; }
            edges.write(a.name); edges.write('\t'); edges.write(b.name); edges.write(attributes); edges.write('\n');
            edgeCount++;
            a.incident = true; b.incident = true;
            if (a != b || loops) { a.out++; b.in++; }
        }
        long degree(Vertex v) { return v.in + v.out; }
        void degrees(Vertex v, Writer output) throws IOException {
            long total = degree(v);
            output.write(v.name + "\t" + (directed ? v.in : total) + "\t" + (directed ? v.out : total) + "\t" + total + "\n");
        }
    }

    static Stats incidence(Path matrix, boolean weighted, boolean directed, String direction, boolean loops,
                           Double cutoff, boolean inclusive, Path dest) throws IOException {
        try (var input = FollowupSupport.textReader(matrix);
             var vertices = writer(dest,"vertices.tsv"); var edges = writer(dest,"edges.tsv");
             var degree = writer(dest,"degree.tsv")) {
            String header = input.readLine();
            if (header == null) throw new IOException("Empty incidence file; supply a labeled matrix");
            String[] names = header.split("\t", -1);
            if (!names[0].equals("name")) throw new IOException("The first matrix header must be name");
            List<Vertex> columns = new ArrayList<>(), rows = new ArrayList<>();
            for (int i = 1; i < names.length; i++) {
                checkEscapes(names[i]);
                columns.add(new Vertex(names[i], (long) Integer.MAX_VALUE + i));
            }
            Graph graph = new Graph(directed, loops, edges);
            edges.write(weighted ? "from\tto\tweight\n" : "from\tto\n");
            vertices.write("name\ttype\n");
            degree.write("name\tin\tout\tall\n");
            long connectedCells = 0;
            for (String line; (line = input.readLine()) != null;) {
                String[] data = line.split("\t", -1);
                if (data.length != names.length) throw new IOException("Wrong incidence width at row " + (rows.size() + 2));
                checkEscapes(data[0]);
                Vertex row = new Vertex(data[0], rows.size());
                rows.add(row);
                for (int j = 1; j < data.length; j++) {
                    double value;
                    try { value = Double.parseDouble(data[j]); }
                    catch (NumberFormatException e) { throw new IOException("Expected a finite matrix cell at row " + (rows.size()+1) + ", column " + (j+1)); }
                    if (!Double.isFinite(value)) throw new IOException("Nonfinite incidence value at row " + (rows.size()+1) + ", column " + (j+1));
                    if (value == 0) continue;
                    connectedCells++;
                    boolean reciprocal = directed && direction.equals("all");
                    // The 1.2.7 R weighted reciprocal builder fails to advance past the reverse edge.
                    if (weighted && reciprocal && connectedCells > 1)
                        throw new IOException("igraph 1.2.7 cannot construct this weighted reciprocal directed matrix: its original endpoint array contains invalid zero vertex IDs.");
                    Vertex column = columns.get(j-1);
                    if (passes(value, cutoff, inclusive)) {
                        String attributes = weighted ? "\t" + data[j] : "";
                        if (directed && direction.equals("in")) graph.add(column, row, attributes);
                        else graph.add(row, column, attributes);
                    }
                    if (reciprocal && passes(weighted ? 0 : value, cutoff, inclusive)) {
                        graph.add(column, row, weighted ? "\t0" : "");
                    }
                }
            }
            long isolates = 0;
            for (List<Vertex> side : List.of(rows, columns)) {
                String type = side == rows ? "FALSE" : "TRUE";
                for (Vertex v : side) {
                    vertices.write(v.name + "\t" + type + "\n");
                    graph.degrees(v, degree);
                    if (!v.incident) isolates++;
                }
            }
            List<String> warnings = weighted && directed && direction.equals("all") && connectedCells == 1
                    ? List.of("igraph 1.2.7 leaves the sole reverse edge weight at zero for a weighted reciprocal matrix. Check whether this original behavior is intended.")
                    : List.of();
            return new Stats((long) rows.size()+columns.size(),graph.edgeCount,isolates,warnings);
        }
    }

    private static boolean passes(double value, Double cutoff, boolean inclusive) {
        return cutoff == null || (inclusive ? value >= cutoff : value > cutoff);
    }

    static Stats edges(Path edgeFile, Path vertexFile, boolean directed, boolean loops, boolean bipartite,
                       Double cutoff, boolean inclusive, String weightField, Path dest) throws IOException {
        Map<String,Vertex> ids = new LinkedHashMap<>();
        Map<String,Boolean> types = new HashMap<>();
        Set<String> warnings = new LinkedHashSet<>();
        try (var vertices = writer(dest,"vertices.tsv"); var edgeOut = writer(dest,"edges.tsv");
             var degree = writer(dest,"degree.tsv")) {
            if (vertexFile != null) {
                try (var table = FollowupSupport.textReader(vertexFile)) {
                    String header = tabHeader(table,"name");
                    int typeColumn = Arrays.asList(header.split("\t",-1)).indexOf("type");
                    if (bipartite && typeColumn < 0) throw new IOException("Supply a vertex type column with TRUE and FALSE for --bipartite true");
                    vertices.write(header + "\n");
                    int width = header.split("\t",-1).length;
                    for (String line; (line=table.readLine())!=null;) {
                        String[] row = tabRow(line,width);
                        String name = vertexName(row[0], warnings);
                        if (ids.putIfAbsent(name,new Vertex(name,ids.size())) != null)
                            throw new IOException("Duplicate vertex name in the supplied vertex table");
                        if (bipartite) {
                            if (!Set.of("TRUE","FALSE").contains(row[typeColumn])) throw new IOException("Bipartite type must be TRUE or FALSE");
                            types.put(name,row[typeColumn].equals("TRUE"));
                        }
                        vertices.write(name); vertices.write(afterFirst(line)); vertices.write('\n');
                    }
                }
            } else {
                if (bipartite) throw new IOException("Supply --vertices with explicit type for --bipartite true");
                vertices.write("name\n");
            }

            // Without a vertex table igraph takes unique(c(from,to)); hold just the two name axes.
            // The task-local spool keeps the edge stream consistent without a second read of a changing input.
            Path spool = dest.resolve(".ordered-edges.tsv");
            try {
                if (vertexFile == null) {
                    LinkedHashSet<String> targets = new LinkedHashSet<>();
                    try (var source = FollowupSupport.textReader(edgeFile); var copy = Files.newBufferedWriter(spool)) {
                        String header = tabHeader(source,"from","to");
                        copy.write(header + "\n");
                        int width = header.split("\t",-1).length;
                        for (String line; (line=source.readLine())!=null;) {
                            String[] row = tabRow(line,width);
                            String from = vertexName(row[0],warnings), to=vertexName(row[1],warnings);
                            ids.computeIfAbsent(from,k -> new Vertex(k,ids.size()));
                            targets.add(to);
                            copy.write(line); copy.write('\n');
                        }
                    }
                    for (String name : targets) ids.computeIfAbsent(name,k -> new Vertex(k,ids.size()));
                    for (Vertex v : ids.values()) vertices.write(v.name+"\n");
                }
                Graph graph = new Graph(directed,loops,edgeOut);
                try (var table = FollowupSupport.textReader(vertexFile == null ? spool : edgeFile)) {
                    String header = tabHeader(table,"from","to");
                    edgeOut.write(header + "\n");
                    List<String> headers = Arrays.asList(header.split("\t",-1));
                    int width = headers.size(), weightIndex = headers.indexOf(weightField);
                    if (cutoff != null && weightIndex < 2) throw new IOException("Specify a numeric edge attribute for --weight-field");
                    for (String line; (line=table.readLine())!=null;) {
                        String[] row = tabRow(line,width);
                        Vertex a=ids.get(vertexName(row[0],warnings)), b=ids.get(vertexName(row[1],warnings));
                        if (a==null || b==null) throw new IOException("An edge endpoint is absent from the supplied vertex table");
                        if (bipartite && types.get(a.name).equals(types.get(b.name))) throw new IOException("Edge does not cross the supplied bipartite vertex types");
                        if (cutoff != null) {
                            double weight;
                            try { weight = Double.parseDouble(row[weightIndex]); }
                            catch (NumberFormatException e) { throw new IOException("Missing or nonnumeric edge weight in " + weightField); }
                            if (!Double.isFinite(weight)) throw new IOException("Nonfinite edge weight in " + weightField);
                            if (!passes(weight, cutoff, inclusive)) continue;
                        }
                        int attributes = line.indexOf('\t',line.indexOf('\t')+1);
                        graph.add(a,b,attributes<0 ? "" : line.substring(attributes));
                    }
                }
                degree.write("name\tin\tout\tall\n");
                long isolates=0;
                for (Vertex v : ids.values()) {
                    graph.degrees(v,degree);
                    if (!v.incident) isolates++;
                }
                return new Stats(ids.size(),graph.edgeCount,isolates,List.copyOf(warnings));
            } finally {
                Files.deleteIfExists(spool);
            }
        }
    }

    private static String afterFirst(String line) {
        int tab=line.indexOf('\t');
        return tab<0 ? "" : line.substring(tab);
    }
    private static BufferedWriter writer(Path directory,String name) throws IOException {
        return Files.newBufferedWriter(directory.resolve(name),StandardCharsets.UTF_8);
    }
    private static String vertexName(String raw, Set<String> warnings) {
        if (!raw.equals("\\N")) return raw;
        warnings.add("An R missing vertex or endpoint name was converted to the literal name NA as in graph_from_data_frame. Check for unintended merging with a vertex already named NA.");
        return "NA";
    }
    private static String tabHeader(BufferedReader in,String... required) throws IOException {
        String header=in.readLine();
        if(header==null) throw new IOException("Missing table header");
        String[] fields=header.split("\t",-1);
        if(fields.length<required.length || !Arrays.equals(required,Arrays.copyOf(fields,required.length)))
            throw new IOException("Expected initial columns " + String.join(", ",required));
        Set<String> seen=new HashSet<>();
        for(String field:fields) {
            checkEscapes(field);
            if(field.isEmpty() || !seen.add(field)) throw new IOException("Attribute headers must be nonempty and unique");
        }
        return header;
    }
    private static String[] tabRow(String line,int width) throws IOException {
        String[] fields=line.split("\t",-1);
        if(fields.length!=width) throw new IOException("Table row width differs from its header");
        for(String field:fields) checkEscapes(field);
        return fields;
    }
    private static void checkEscapes(String field) throws IOException {
        if(field.equals("\\N")) return;
        for(int i=field.indexOf('\\'); i>=0; i=field.indexOf('\\',i+1)) {
            if(++i>=field.length() || "\\trn".indexOf(field.charAt(i))<0)
                throw new IOException("Invalid TSV escape; encode a literal backslash as two backslashes");
        }
    }
}
