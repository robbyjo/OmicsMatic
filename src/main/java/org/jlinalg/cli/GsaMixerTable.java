/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;

/** Streaming reader for upstream tabular results and MAGMA whitespace tables. */
final class GsaMixerTable implements AutoCloseable {
    private final Path path;
    private final BufferedReader reader;
    private final boolean whitespace;
    private final Map<String,Integer> index = new LinkedHashMap<>();
    private long lineNumber;
    private String[] current;

    GsaMixerTable(Path path, boolean whitespace) throws IOException {
        this.path = path;
        this.whitespace = whitespace;
        reader = FollowupSupport.textReader(path);
        try {
            String line = nextLine();
            if (line == null) throw invalid("Missing header");
            String[] header = split(line);
            for (int i = 0; i < header.length; i++) {
                String column = header[i];
                if (column.isBlank() || index.putIfAbsent(column, i) != null)
                    throw invalid("Empty or duplicate header field " + column);
            }
        } catch (IOException | RuntimeException error) {
            reader.close();
            throw error;
        }
    }

    List<String> columns() { return List.copyOf(index.keySet()); }
    boolean has(String name) { return index.containsKey(name); }

    String column(String... alternatives) {
        for (String name : alternatives) if (has(name)) return name;
        throw invalid("Expected column " + String.join(" or ", alternatives));
    }

    void require(String... columns) {
        for (String column : columns) column(column);
    }

    boolean next() throws IOException {
        String line = nextLine();
        if (line == null) return false;
        current = split(line);
        if (current.length != index.size())
            throw invalid("Expected " + index.size() + " columns, found " + current.length);
        return true;
    }

    String get(String name) { return current[index.get(column(name))]; }
    String[] copyRow() { return current.clone(); }
    double number(String name) { return numberValue(get(name)); }

    static double numberValue(String s) {
        return switch (s.trim().toLowerCase(Locale.ROOT)) {
            case "", "na", "nan", "n/a" -> Double.NaN;
            case "inf", "+inf", "infinity", "+infinity" -> Double.POSITIVE_INFINITY;
            case "-inf", "-infinity" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(s);
        };
    }

    static double probability(String text) {
        double p = numberValue(text);
        if (!Double.isNaN(p) && !(p >= 0 && p <= 1))
            throw new IllegalArgumentException("P value outside [0,1]: " + text);
        return p;
    }

    IllegalArgumentException invalid(String reason) {
        return new IllegalArgumentException(path + " line " + lineNumber + ": " + reason);
    }

    private String nextLine() throws IOException {
        String line;
        while ((line = reader.readLine()) != null) {
            lineNumber++;
            if (lineNumber == 1 && line.startsWith("\uFEFF")) line = line.substring(1);
            if (!line.isBlank() && !line.startsWith("#")) return line;
        }
        return null;
    }

    private String[] split(String line) {
        return whitespace ? line.strip().split("\\s+") : line.split("\t", -1);
    }

    @Override public void close() throws IOException { reader.close(); }
}
