/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

final class ScibMetricsInputs {
    private ScibMetricsInputs() {}
    record Embedding(List<String> ids, double[][] x) {
        double[][] align(List<String> order) throws IOException {
            if (ids.equals(order)) return x;
            if (ids.size() != order.size()) throw new IOException("Pre and post cell sets differ");
            var index = new HashMap<String,Integer>();
            for (int i = 0; i < ids.size(); i++) index.put(ids.get(i), i);
            double[][] aligned = new double[order.size()][];
            for (int i = 0; i < order.size(); i++) {
                Integer j = index.get(order.get(i));
                if (j == null) throw new IOException("Post embedding is missing cell " + order.get(i));
                aligned[i] = x[j];
            }
            return aligned;
        }
    }

    static Embedding embedding(Path path) throws IOException {
        var ids = new ArrayList<String>();
        var seen = new HashSet<String>();
        var x = new ArrayList<double[]>();
        try (var table = MilopyTable.open(path)) {
            if (table.header.size() < 2 || !"cell".equals(table.header.get(0)))
                throw new IOException("Coordinate TSV must begin with cell followed by numeric coordinate columns");
            for (CSVRecord row; (row = table.next()) != null;) {
                ids.add(MilopyTable.unique(seen, row.get(0), "cell"));
                double[] point = new double[row.size()-1];
                for (int i = 1; i < row.size(); i++) {
                    point[i-1] = GgdistData.number(row.get(i));
                    if (!Double.isFinite(point[i-1])) throw new IOException("Nonfinite coordinate for cell " + row.get(0) + ", column " + table.header.get(i));
                }
                x.add(point);
            }
        }
        if (ids.isEmpty()) throw new IOException("No coordinate rows in " + path.getFileName());
        return new Embedding(ids,x.toArray(double[][]::new));
    }

    static String[][] metadata(Path path, List<String> ids, String... keys) throws IOException {
        var lookup = new HashMap<String,String[]>();
        try (var t = MilopyTable.open(path)) {
            int id = t.column("cell");
            int[] columns = new int[keys.length];
            for (int j = 0; j < keys.length; j++) columns[j] = t.column(keys[j]);
            for (CSVRecord row; (row = t.next()) != null;) {
                String cell = row.get(id);
                String[] fields = new String[keys.length];
                for (int j = 0; j < keys.length; j++) fields[j] = row.get(columns[j]);
                if (cell.isEmpty() || lookup.putIfAbsent(cell, fields) != null) throw new IOException("Empty or duplicate metadata cell " + cell);
            }
        }
        String[][] values = new String[keys.length][ids.size()];
        for (int i = 0; i < ids.size(); i++) {
            String[] fields = lookup.get(ids.get(i));
            if (fields == null) throw new IOException("Missing metadata for cell " + ids.get(i));
            for (int j = 0; j < keys.length; j++) {
                if (fields[j].isEmpty()) throw new IOException("Supply a value for " + keys[j] + " for cell " + ids.get(i));
                values[j][i] = fields[j];
            }
        }
        return values;
    }
}
