/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPInputStream;

/** Header-indexed reader for the original unquoted, tab-separated benchmark files. */
final class GwasE2gTsv implements AutoCloseable {
    private final Path path;
    private final BufferedReader input;
    private final Map<String, Integer> columns = new HashMap<>();
    private final List<String> headers;
    private final int width;
    private long line = 1;
    private String[] values;

    static BufferedReader open(Path file) throws IOException {
        BufferedInputStream stream = new BufferedInputStream(Files.newInputStream(file));
        try {
            stream.mark(2);
            boolean gzip = stream.read() == 31 && stream.read() == 139;
            stream.reset();
            InputStream decoded = gzip ? new GZIPInputStream(stream) : stream;
            return new BufferedReader(new InputStreamReader(decoded, StandardCharsets.UTF_8));
        } catch (IOException failure) {
            stream.close();
            throw failure;
        }
    }

    GwasE2gTsv(Path path, String... required) throws IOException {
        this.path = path;
        this.input = open(path);
        try {
            String first = input.readLine();
            if (first == null) throw new IOException(path + " is empty; expected a TSV header");
            String[] header = first.split("\t", -1);
            headers = List.of(header);
            width = header.length;
            for (int i = 0; i < width; i++) {
                if (columns.putIfAbsent(header[i], i) != null) {
                    throw new IOException(path + ": duplicate column " + header[i]);
                }
            }
            for (String field : required) {
                if (!columns.containsKey(field)) throw new IOException(path + ": missing column " + field);
            }
        } catch (IOException failure) {
            input.close();
            throw failure;
        }
    }

    boolean next() throws IOException {
        String text = input.readLine();
        if (text == null) return false;
        line++;
        values = text.split("\t", -1);
        if (values.length != width) {
            throw new IOException(path + ":" + line + ": expected " + width + " tab-separated fields, found " + values.length);
        }
        return true;
    }

    List<String> headers() { return headers; }
    List<String> fields() { return List.of(values); }
    String get(String column) { return values[columns.get(column)]; }
    long line() { return line; }
    @Override public void close() throws IOException { input.close(); }
}
