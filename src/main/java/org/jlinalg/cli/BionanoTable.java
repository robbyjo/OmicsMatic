/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/** Bionano tab-separated maps and pipeline exports can prefix the column header with # or #h. */
final class BionanoTable implements AutoCloseable {
    private final BufferedReader reader;
    private final Path path;
    private final Map<String,Integer> columns = new HashMap<>();
    final List<String> header;
    private long line;
    private String[] row;

    BionanoTable(Path path, String first, String... required) throws IOException {
        this.path = path;
        reader = FollowupSupport.textReader(path);
        try {
            String text;
            while ((text = reader.readLine()) != null) {
                line++;
                String candidate = text.replaceFirst("^\\uFEFF", "").stripLeading();
                if (candidate.length() > 2 && candidate.startsWith("#h") && Character.isWhitespace(candidate.charAt(2)))
                    candidate = candidate.substring(2).stripLeading();
                else if (candidate.startsWith("#")) candidate = candidate.substring(1).stripLeading();
                String[] names = candidate.split("\t", -1);
                if (!names[0].equals(first)) continue;
                header = List.copyOf(Arrays.asList(names));
                for (int i = 0; i < names.length; i++) {
                    if (names[i].isBlank() || columns.put(names[i], i) != null)
                        throw error("blank or duplicate column name");
                }
                for (String column : required) if (!has(column)) throw error("missing column " + column);
                return;
            }
            throw error("expected a tab-separated Bionano header beginning with " + first);
        } catch (IOException | RuntimeException e) {
            reader.close();
            throw e;
        }
    }

    boolean next() throws IOException {
        String text;
        while ((text = reader.readLine()) != null) {
            line++;
            if (text.isBlank() || text.startsWith("#")) continue;
            row = text.split("\t", -1);
            if (row.length != header.size()) throw error("wrong number of columns");
            return true;
        }
        return false;
    }

    String value(String column) { return row[columns.get(column)]; }
    boolean has(String column) { return columns.containsKey(column); }
    String[] fields() { return row.clone(); }
    double number(String name) throws IOException {
        String text = value(name);
        if (text.isEmpty() || text.equals(".") || text.equals("NA") || text.equals("NaN")) return Double.NaN;
        try {
            double x = Double.parseDouble(text);
            if (Double.isFinite(x)) return x;
        } catch (NumberFormatException ignored) { }
        throw error("invalid " + name + " = " + text);
    }
    double nonnegative(String name) throws IOException {
        double x = number(name);
        if (x < 0) throw error("negative " + name);
        return x;
    }
    long integer(String name) throws IOException {
        try { return Long.parseLong(value(name)); }
        catch (NumberFormatException e) { throw error("invalid integer " + name + " = " + value(name)); }
    }
    IOException error(String issue) { return new IOException(path.getFileName() + " line " + line + ": " + issue); }
    @Override public void close() throws IOException { reader.close(); }
}
