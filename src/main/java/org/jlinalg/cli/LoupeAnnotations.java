/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeSet;
import java.util.regex.Pattern;

/** Validates optional Loupe annotations against the matrix and preserves their exact field text. */
final class LoupeAnnotations {
    private static final Pattern DECIMAL = Pattern.compile(
            "[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    private LoupeAnnotations() {}

    private record Table(String header, String[] rows, int count) {
        void write(Path path) throws IOException {
            try (var out = Files.newBufferedWriter(path, StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW)) {
                out.write(header);
                out.write('\n');
                for (String row : rows) {
                    out.write(row);
                    out.write('\n');
                }
            }
        }
    }

    static void prepare(Path clusters, Path projections, List<String> barcodes,
                        Path dir, Map<String, Object> meta) throws IOException {
        Map<String, Integer> index = new HashMap<>();
        if (clusters != null || projections != null) {
            for (String barcode : barcodes) {
                if (!plain(barcode) || index.put(barcode, index.size()) != null)
                    throw new IOException("Supply distinct nonempty matrix barcodes without padding or controls.");
            }
            if (index.isEmpty()) throw new IOException("Supply matrix barcodes before adding annotations.");
        }

        // Validate both tables before emitting either one. Retain original lines, including numeric spelling.
        Table groups = clusters == null ? null : read(clusters, index, false);
        Table coords = projections == null ? null : read(projections, index, true);
        if (groups != null) groups.write(dir.resolve("clusters.tsv"));
        if (coords != null) coords.write(dir.resolve("projections.tsv"));
        meta.put("clusters", groups == null ? 0 : groups.count());
        meta.put("projections", coords == null ? 0 : coords.count());
    }

    private static Table read(Path file, Map<String, Integer> index, boolean projection) throws IOException {
        String table = projection ? "projections" : "clusters";
        try (var input = VisiumInputs.reader(file)) {
            String header = input.readLine();
            if (header == null) throw new IOException("Missing " + table + " header.");
            String[] columns = header.split("\t", -1);
            int count = validateHeader(columns, table, projection);
            String[] rows = new String[index.size()];
            int line = 1;
            for (String row; (row = input.readLine()) != null;) {
                line++;
                String[] fields = row.split("\t", -1);
                if (fields.length != columns.length)
                    throw new IOException("Expected " + columns.length + " fields in " + table + " at line " + line + ".");
                Integer slot = index.get(fields[0]);
                if (slot == null || rows[slot] != null)
                    throw new IOException("Unknown or duplicate barcode in " + table + " at line " + line + ".");
                for (int i = 1; i < fields.length; i++) {
                    if (projection && !finiteDecimal(fields[i]))
                        throw new IOException("Expected a finite decimal in projections at line " + line + ", column " + (i + 1) + ".");
                    if (!projection && !plain(fields[i]))
                        throw new IOException("Supply a nonempty cluster label without padding or controls at line "
                                + line + ", column " + (i + 1) + ".");
                }
                rows[slot] = row;
            }
            if (line - 1 != rows.length)
                throw new IOException("Missing matrix barcodes in " + table + ". Supply one row per barcode.");
            return new Table(header, rows, count);
        }
    }

    private static int validateHeader(String[] columns, String table, boolean projection) throws IOException {
        if (columns.length < 2 || !columns[0].equals("barcode"))
            throw new IOException("Start the " + table + " header with barcode followed by named columns.");
        var names = new TreeSet<>(String.CASE_INSENSITIVE_ORDER);
        for (String column : columns) {
            if (!plain(column) || !names.add(column))
                throw new IOException("Use distinct, nonempty " + table + " column names without padding or controls.");
        }
        if (!projection) return columns.length - 1;

        // Keep projection names distinct from one another and from the barcode and coordinate fields.
        for (int i = 1; i < columns.length; i += 2) {
            String x = columns[i];
            if (i + 1 >= columns.length || !x.endsWith("_1"))
                throw new IOException("Supply adjacent NAME_1 and NAME_2 projection columns.");
            String name = x.substring(0, x.length() - 2);
            if (!plain(name) || !columns[i + 1].equals(name + "_2") || !names.add(name))
                throw new IOException("Use distinct projection names with exactly matching NAME_1 and NAME_2 columns.");
        }
        return (columns.length - 1) / 2;
    }

    private static boolean plain(String text) {
        if (text == null || text.isEmpty()) return false;
        if (space(text.charAt(0)) || space(text.charAt(text.length() - 1))) return false;
        for (int i = 0; i < text.length(); i++) {
            char c = text.charAt(i);
            if (Character.isISOControl(c) || c == '\u2028' || c == '\u2029' || c == '\uFEFF') return false;
        }
        return true;
    }

    private static boolean space(char c) {
        return Character.isWhitespace(c) || Character.isSpaceChar(c);
    }

    private static boolean finiteDecimal(String text) {
        if (!DECIMAL.matcher(text).matches()) return false;
        try {
            return Double.isFinite(Double.parseDouble(text));
        } catch (NumberFormatException e) {
            return false;
        }
    }
}
