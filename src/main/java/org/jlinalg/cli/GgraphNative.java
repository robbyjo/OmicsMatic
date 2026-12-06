/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Ordered graph tables for the ggraph 2.1.0 paper layouts. An edge's identity is its input row. */
final class GgraphNative {
    static final String HELP = """
        ggraph layout --nodes NODES.tsv --edges EDGES.tsv --algorithm linear|fr [--seed INT]
          [--iterations 500] [--weights COLUMN] --out NEW
        ggraph edge-paths --nodes LAYOUT.tsv --edges EDGES.tsv --geometry link|link0|arc
          [--points 100] [--width-column COLUMN --width-min 1 --width-max 6]
          [--strength 1 --fold false] --out NEW
        """;

    private GgraphNative() { }

    static Set<String> options(String op) {
        return switch (op) {
            case "layout" -> Set.of("nodes","edges","algorithm","seed","iterations","weights","out");
            case "edge-paths" -> Set.of("nodes","edges","geometry","points","width-column","width-min","width-max","strength","fold","out");
            default -> throw new IllegalArgumentException("Unknown ggraph native operation: " + op);
        };
    }

    static Set<String> inputs(String op) {
        options(op);
        return Set.of("nodes","edges");
    }

    record Table(List<String> columns,List<String[]> rows) {
        static Table read(Path path) throws IOException {
            try (OmniPathTable reader = new OmniPathTable(path)) {
                List<String[]> records = new ArrayList<>();
                String[] row;
                while ((row = reader.next()) != null) records.add(row);
                return new Table(reader.header(), records);
            }
        }

        int column(String key) {
            int i = columns.indexOf(key);
            if (i < 0) throw new IllegalArgumentException("Missing table column: " + key);
            return i;
        }

        void write(Path path) throws IOException {
            FollowupSupport.table(path, columns, rows);
        }
    }

    record Graph(Table nodes,Table edges,int[] from,int[] to) {
        static Graph read(Map<String,String> opts) throws IOException {
            Table nodes = Table.read(Path.of(FollowupSupport.required(opts,"nodes")));
            Table edges = Table.read(Path.of(FollowupSupport.required(opts,"edges")));
            int name = nodes.column("name");
            Map<String,Integer> vertices = new HashMap<>();
            for (int i = 0; i < nodes.rows.size(); i++) {
                String id = nodes.rows.get(i)[name];
                if (id.isEmpty() || vertices.put(id, i) != null)
                    throw new IllegalArgumentException("Empty or duplicate vertex name at node row " + (i+1));
            }
            int f = edges.column("from"), t = edges.column("to");
            int[] from = new int[edges.rows.size()], to = new int[from.length];
            for (int i = 0; i < from.length; i++) {
                String[] edge = edges.rows.get(i);
                Integer source = vertices.get(edge[f]), target = vertices.get(edge[t]);
                if (source == null || target == null)
                    throw new IllegalArgumentException("Unknown endpoint at edge row " + (i+1) + ": " + edge[f] + " -> " + edge[t]);
                from[i] = source;
                to[i] = target;
            }
            return new Graph(nodes, edges, from, to);
        }
    }

    static Map<String,Object> run(String op, Map<String,String> opts, Path products) throws IOException {
        Graph graph = Graph.read(opts);
        return switch (op) {
            case "layout" -> GgraphNativeLayout.write(graph, opts, products);
            case "edge-paths" -> GgraphNativePaths.write(graph, opts, products);
            default -> throw new IllegalArgumentException("Unknown ggraph native operation: " + op);
        };
    }

    static Table withCoordinates(Table nodes, double[] x, double[] y) {
        List<String> columns = new ArrayList<>(List.of("name","x","y"));
        int[] attrs = java.util.stream.IntStream.range(0, nodes.columns.size())
            .filter(i -> !columns.contains(nodes.columns.get(i))).toArray();
        for (int attr : attrs) columns.add(nodes.columns.get(attr));
        List<String[]> rows = new ArrayList<>(nodes.rows.size());
        int name = nodes.column("name");
        for (int i = 0; i < x.length; i++) {
            String[] source = nodes.rows.get(i);
            String[] row = Arrays.copyOf(new String[]{source[name],Double.toString(x[i]),Double.toString(y[i])}, columns.size());
            for (int j = 0; j < attrs.length; j++) row[3+j] = source[attrs[j]];
            rows.add(row);
        }
        return new Table(columns,rows);
    }
}
