/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/** Streams original resource tables, including TSV.gz, without loading their evidence columns into memory. */
final class OmniPathTable implements AutoCloseable {
    private final Path path;
    private final BufferedReader reader;
    private final List<String> header;
    private final Map<String, Integer> columns = new HashMap<>();
    private long lineNumber = 1;

    OmniPathTable(Path path) throws IOException {
        this.path = path;
        reader = FollowupSupport.textReader(path);
        try {
            String first = reader.readLine();
            if (first == null) throw new IOException("Empty table: " + path);
            if (first.startsWith("\uFEFF")) first = first.substring(1);
            header = List.copyOf(fields(first));
            for (int i = 0; i < header.size(); i++) {
                String name = header.get(i);
                if (name.isBlank() || columns.put(name, i) != null)
                    throw new IOException("Blank or duplicate column in " + path + ": " + name);
            }
        } catch (IOException | RuntimeException e) {
            reader.close();
            throw e;
        }
    }

    List<String> header() { return header; }

    int column(String name) throws IOException {
        Integer index = columns.get(name);
        if (index == null) throw new IOException("Missing column '" + name + "' in " + path);
        return index;
    }

    String[] next() throws IOException {
        String line;
        while ((line = reader.readLine()) != null) {
            lineNumber++;
            if (line.isEmpty()) continue;
            List<String> values = fields(line);
            if (values.size() != header.size())
                throw new IOException("Expected " + header.size() + " columns at " + path + " line " + lineNumber
                    + ", found " + values.size());
            return values.toArray(String[]::new);
        }
        return null;
    }

    private List<String> fields(String line) throws IOException {
        return line.indexOf('"') >= 0 ? DelimitedData.parse(line, '\t', lineNumber, path)
            : java.util.Arrays.asList(line.split("\t", -1));
    }

    @Override public void close() throws IOException { reader.close(); }
}
