/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import org.apache.commons.csv.CSVFormat;

record BbknnInputs(List<String> cells, List<String> batches, double[][] coordinates, int availablePcs) {
    private static final CSVFormat TSV = CSVFormat.DEFAULT.builder().setDelimiter('\t').setIgnoreEmptyLines(false).get();

    static BbknnInputs read(Path embedding, Path metadata, String cellColumn, String batchColumn, int nPcs) throws IOException {
        Map<String, String> labels = readBatches(metadata, cellColumn, batchColumn);
        var cells = new ArrayList<String>();
        var seen = new HashSet<String>();
        var batches = new ArrayList<String>();
        var coords = new ArrayList<double[]>();
        try (var in = open(embedding); var file = TSV.parse(in)) {
            var records = file.iterator();
            if (!records.hasNext()) throw new IOException("Embedding table is empty");
            var header = records.next().toList();
            int available = header.size() - 1;
            if (available < 1) throw new IOException("Embedding requires a cell ID and at least one coordinate column");
            var columns = header.subList(1, header.size());
            if (columns.stream().anyMatch(String::isEmpty) || new HashSet<>(columns).size() != available)
                throw new IOException("Coordinate column names must be nonempty and unique");
            int used = Math.min(available, nPcs);
            while (records.hasNext()) {
                var row = records.next();
                GgdistData.size(row, header.size());
                String id = row.get(0);
                if (id.isEmpty() || !seen.add(id)) throw new IOException("Empty or duplicate embedding cell ID: " + id);
                String batch = labels.get(id);
                if (batch == null || batch.isEmpty()) throw new IOException("Missing batch label in " + batchColumn + " for cell " + id);
                var point = new double[used];
                for (int j = 0; j < used; j++) {
                    String value = row.get(j + 1);
                    try { point[j] = Double.parseDouble(value); }
                    catch (NumberFormatException ex) { throw new IOException("Invalid coordinate for cell " + id + " in " + columns.get(j), ex); }
                    if (!Double.isFinite(point[j])) throw new IOException("Nonfinite coordinate for cell " + id + " in " + columns.get(j));
                }
                cells.add(id);
                batches.add(batch);
                coords.add(point);
            }
            if (cells.isEmpty()) throw new IOException("No cells in embedding");
            return new BbknnInputs(cells, batches, coords.toArray(double[][]::new), available);
        }
    }

    private static BufferedReader open(Path path) throws IOException {
        var reader = FollowupSupport.textReader(path);
        try {
            reader.mark(1);
            if (reader.read() != 0xfeff) reader.reset();
            return reader;
        } catch (IOException ex) {
            reader.close();
            throw ex;
        }
    }

    private static Map<String, String> readBatches(Path path, String cellColumn, String batchColumn) throws IOException {
        var labels = new HashMap<String, String>();
        try (var in = open(path); var file = TSV.parse(in)) {
            var records = file.iterator();
            if (!records.hasNext()) throw new IOException("Cell metadata is empty");
            var header = records.next().toList();
            if (new HashSet<>(header).size() != header.size()) throw new IOException("Duplicate metadata column name");
            int id = header.indexOf(cellColumn);
            int batch = header.indexOf(batchColumn);
            if (id < 0 || batch < 0) throw new IOException("Cell metadata requires the selected columns '" + cellColumn + "' and '" + batchColumn + "'");
            while (records.hasNext()) {
                var row = records.next();
                GgdistData.size(row, header.size());
                String cell = row.get(id);
                if (cell.isEmpty() || labels.putIfAbsent(cell, row.get(batch)) != null)
                    throw new IOException("Empty or duplicate metadata cell ID: " + cell);
            }
        }
        return labels;
    }
}
