/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;

/** UTF-8 indexed axes and row-oriented storage for the gene-by-cell counts. */
final class CellexCounts {
    record Axes(List<String> genes, List<String> types, int[] labels) {}
    record Matrix(int[][] columns, double[][] values) {}
    private CellexCounts() {}

    static Axes axes(Path geneFile, Path cellFile) throws IOException {
        List<String> genes = new ArrayList<>(), groups = new ArrayList<>();
        var seen = new HashSet<String>();
        try (var input = VisiumInputs.reader(geneFile)) {
            if (!"gene_id".equals(input.readLine())) throw new IOException("Gene table header must be gene_id.");
            for (String line; (line = input.readLine()) != null;) {
                if (invalid(line) || !seen.add(line)) throw new IOException("Empty, duplicate or invalid gene ID: " + line);
                genes.add(line);
            }
        }
        seen.clear();
        try (var input = VisiumInputs.reader(cellFile)) {
            if (!"cell_id\tcell_type".equals(input.readLine())) throw new IOException("Cell table requires cell_id and cell_type in matrix column order.");
            for (String line; (line = input.readLine()) != null;) {
                String[] fields = line.split("\t", -1);
                if (fields.length != 2 || invalid(fields[0]) || invalid(fields[1]) || !seen.add(fields[0])) {
                    throw new IOException("Duplicate or invalid cell ID or type at cell header row " + (groups.size() + 2));
                }
                groups.add(fields[1]);
            }
        }
        var types = new ArrayList<>(new HashSet<>(groups));
        types.sort((a,b) -> Arrays.compare(a.codePoints().toArray(), b.codePoints().toArray()));
        if (genes.isEmpty() || types.size() < 2) throw new IOException("Supply genes and at least two annotated cell types.");
        var index = new HashMap<String,Integer>();
        for (int i = 0; i < types.size(); i++) index.put(types.get(i),i);
        return new Axes(genes,types,groups.stream().mapToInt(index::get).toArray());
    }

    private static boolean invalid(String value) {
        return value.isBlank() || value.chars().anyMatch(Character::isISOControl);
    }

    @FunctionalInterface
    private interface Entry { void add(int row,int column,double value); }

    static Matrix read(Path path, Axes axes) throws IOException {
        int n = axes.genes().size();
        int[] offsets = new int[n];
        scan(path, axes, (r,c,v) -> offsets[r] = Math.incrementExact(offsets[r]));
        int[][] columns = new int[n][];
        double[][] values = new double[n][];
        for (int r = 0; r < n; r++) {
            columns[r] = new int[offsets[r]];
            values[r] = new double[offsets[r]];
        }
        Arrays.fill(offsets,0);
        scan(path, axes, (r,c,v) -> {
            int i = offsets[r]++;
            if (i >= columns[r].length) throw new IllegalArgumentException("Matrix changed between reads.");
            columns[r][i] = c;
            values[r][i] = v;
        });
        for (int r = 0; r < n; r++) {
            if (offsets[r] != columns[r].length) throw new IOException("Matrix changed between reads.");
        }
        return new Matrix(columns,values);
    }

    private static void scan(Path path, Axes axes, Entry consumer) throws IOException {
        try (var input = VisiumInputs.reader(path)) {
            String header = input.readLine();
            boolean integer = "%%MatrixMarket matrix coordinate integer general".equalsIgnoreCase(header);
            if (!integer && !"%%MatrixMarket matrix coordinate real general".equalsIgnoreCase(header)) {
                throw new IOException("Supply an integer or real general coordinate Matrix Market file.");
            }
            String line;
            do { line = input.readLine(); }
            while (line != null && (line.isBlank() || line.stripLeading().startsWith("%")));
            if (line == null) throw new IOException("Missing matrix dimensions.");
            String[] dimensions = line.strip().split("\\s+");
            if (dimensions.length != 3 || Integer.parseInt(dimensions[0]) != axes.genes().size() ||
                    Integer.parseInt(dimensions[1]) != axes.labels().length) throw new IOException("Matrix dimensions differ from gene or cell axes.");
            long expected = Long.parseLong(dimensions[2]), entries = 0;
            if (expected < 0) throw new IOException("Negative matrix entry count.");
            int[] bounds = new int[6];
            while ((line = input.readLine()) != null) {
                int pos = 0;
                while (pos < line.length() && Character.isWhitespace(line.charAt(pos))) pos++;
                if (pos == line.length() || line.charAt(pos) == '%') continue;
                for (int k = 0; k < 3; k++) {
                    bounds[2*k] = pos;
                    while (pos < line.length() && !Character.isWhitespace(line.charAt(pos))) pos++;
                    bounds[2*k+1] = pos;
                    while (pos < line.length() && Character.isWhitespace(line.charAt(pos))) pos++;
                }
                if (pos != line.length() || bounds[4] == bounds[5] || ++entries > expected) {
                    throw new IOException("Unexpected coordinate or entry count at entry " + entries);
                }
                int row = Integer.parseInt(line,bounds[0],bounds[1],10)-1;
                int col = Integer.parseInt(line,bounds[2],bounds[3],10)-1;
                double v = integer ? Long.parseLong(line,bounds[4],bounds[5],10) :
                        Double.parseDouble(line.substring(bounds[4],bounds[5]));
                if (row < 0 || row >= axes.genes().size() || col < 0 || col >= axes.labels().length ||
                        !Double.isFinite(v) || v < 0) throw new IOException("Invalid coordinate or count at entry " + entries);
                consumer.add(row,col,v);
            }
            if (entries != expected) throw new IOException("Matrix ended after " + entries + " of " + expected + " entries.");
        }
    }
}
