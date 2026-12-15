/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.Iterator;
import java.util.List;
import java.util.Set;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVParser;
import org.apache.commons.csv.CSVRecord;

final class MilopyTable implements AutoCloseable {
    private static final CSVFormat TSV = CSVFormat.RFC4180.builder().setDelimiter('\t').setIgnoreEmptyLines(true).get();
    private final CSVParser parser;
    private final Iterator<CSVRecord> iterator;
    final List<String> header;

    private MilopyTable(CSVParser parser) throws IOException {
        this.parser = parser;
        iterator = parser.iterator();
        if (!iterator.hasNext()) throw new IOException("Expected a tab-separated header");
        header = iterator.next().toList();
        if (header.stream().anyMatch(String::isEmpty) || new HashSet<>(header).size() != header.size())
            throw new IOException("Empty or duplicate column name");
    }

    static MilopyTable open(Path path) throws IOException {
        BufferedReader in = FollowupSupport.textReader(path);
        try {
            in.mark(1);
            if (in.read() != 0xfeff) in.reset();
            return new MilopyTable(TSV.parse(in));
        } catch (IOException | RuntimeException ex) {
            in.close();
            throw ex;
        }
    }

    int column(String name) throws IOException {
        int i = header.indexOf(name);
        if (i < 0) throw new IOException("Missing column '" + name + "'");
        return i;
    }

    CSVRecord next() throws IOException {
        if (!iterator.hasNext()) return null;
        var row = iterator.next();
        GgdistData.size(row, header.size());
        return row;
    }

    static String unique(Set<String> seen, String id, String name) throws IOException {
        if (id.isEmpty() || !seen.add(id)) throw new IOException("Empty or duplicate " + name + ": " + id);
        return id;
    }

    static List<String> axis(Path path, String name) throws IOException {
        var list = new ArrayList<String>();
        try (var table = open(path)) {
            int col = table.column(name);
            var seen = new HashSet<String>();
            for (CSVRecord row; (row = table.next()) != null;)
                list.add(unique(seen, row.get(col), name));
        }
        return list;
    }

    @Override public void close() throws IOException { parser.close(); }
}
