/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;

final class DecouplerMetadata {
    static final CSVFormat TSV = CSVFormat.DEFAULT.builder().setDelimiter('\t').setIgnoreEmptyLines(false).get();
    record Key(String sample, String group) {}
    private final List<String> headers;
    private final Map<String, List<String>> cells;
    private final int cellIndex;
    private final int sampleIndex;
    private final List<Integer> groupIndices;
    private final String joinedGroup;

    DecouplerMetadata(Path path, String cellColumn, String sampleColumn, List<String> groupColumns) throws IOException {
        cells = new HashMap<>();
        try (var in = FollowupSupport.textReader(path); var parser = TSV.parse(in)) {
            var records = parser.iterator();
            if (!records.hasNext()) throw new IOException("Cell metadata is empty");
            headers = validatedHeader(records.next(), "metadata");
            cellIndex = column(cellColumn);
            sampleIndex = column(sampleColumn);
            groupIndices = new ArrayList<>();
            if (!groupColumns.equals(List.of(sampleColumn))) {
                for (String group : groupColumns) groupIndices.add(column(group));
            }
            joinedGroup = groupIndices.size() > 1 ? String.join("_", groupColumns) : null;
            while (records.hasNext()) {
                var row = records.next();
                if (row.size() != headers.size()) throw new IOException("Metadata width differs at record " + row.getRecordNumber());
                String id = row.get(cellIndex);
                if (id.isEmpty() || cells.putIfAbsent(id, row.toList()) != null)
                    throw new IOException("Metadata contains an empty or duplicate cell ID: " + id);
            }
        }
    }

    static List<String> validatedHeader(CSVRecord record, String table) throws IOException {
        List<String> names = record.toList();
        if (names.stream().anyMatch(String::isEmpty) || new HashSet<>(names).size() != names.size())
            throw new IOException("Empty or duplicate " + table + " column names");
        return names;
    }

    private int column(String name) throws IOException {
        int index = headers.indexOf(name);
        if (index < 0) throw new IOException("Cell metadata is missing column " + name);
        return index;
    }

    record Aligned(List<String> samples, List<String> groups, List<String> keptHeaders,
                   List<Integer> keptIndices, Map<Key, List<String>> firstRow, String joinedGroup) {}

    Aligned align(List<String> cellIds) throws IOException {
        List<String> samples = new ArrayList<>(cellIds.size());
        List<String> groups = groupIndices.isEmpty() ? null : new ArrayList<>(cellIds.size());
        Map<Key, List<String>> first = new HashMap<>();
        boolean[] constant = new boolean[headers.size()];
        Arrays.fill(constant, true);
        constant[cellIndex] = false;
        for (String cell : cellIds) {
            List<String> row = cells.get(cell);
            if (row == null) throw new IOException("No cell metadata for " + cell);
            String sample = row.get(sampleIndex);
            if (sample.isEmpty()) throw new IOException("Missing sample for cell " + cell);
            String group = null;
            if (groups != null) {
                var labels = new ArrayList<String>(groupIndices.size());
                for (int index : groupIndices) {
                    String label = row.get(index);
                    if (label.isEmpty()) throw new IOException("Missing group for cell " + cell);
                    labels.add(label);
                }
                group = String.join("_", labels);
                groups.add(group);
            }
            samples.add(sample);
            var previous = first.putIfAbsent(new Key(sample, group), row);
            if (previous != null) {
                for (int i = 0; i < constant.length; i++)
                    if (constant[i] && !previous.get(i).equals(row.get(i))) constant[i] = false;
            }
        }
        var names = new ArrayList<String>();
        var indices = new ArrayList<Integer>();
        for (int i = 0; i < constant.length; i++) {
            String name = headers.get(i);
            if (constant[i] && !name.equals(joinedGroup) && !name.equals("psbulk_n_cells") && !name.equals("psbulk_counts")) {
                names.add(name);
                indices.add(i);
            }
        }
        return new Aligned(samples, groups, names, indices, first, joinedGroup);
    }
}
