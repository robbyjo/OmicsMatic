/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Prepare sample-by-type counts from plain string labels on per-cell observation rows. */
final class SccodaAggregate {
    private SccodaAggregate() {}

    private static final class Sample {
        final Map<String,Long> counts = new HashMap<>();
        final List<String> covariates;
        Sample(List<String> values) { covariates = values; }
    }

    static void write(Path cells, String sampleColumn, String typeColumn, List<String> covariates, Path results,
                      Map<String,Object> manifest, List<String> warnings) throws IOException {
        if (sampleColumn.equals(typeColumn)) throw new IOException("Use distinct sample and cell-type columns.");
        if (covariates.contains("sample_id") || covariates.contains(typeColumn) || covariates.contains(sampleColumn)
                || new HashSet<>(covariates).size() != covariates.size()) {
            throw new IOException("Specify each covariate once, separately from the sample ID and cell type.");
        }
        var samples = new HashMap<String,Sample>();
        var cellTypes = new HashSet<String>();
        long retained = 0, excluded = 0;
        try (var reader = FollowupSupport.textReader(cells)) {
            String first = reader.readLine();
            if (first == null) throw new IOException("The per-cell table is empty. Supply a TSV with column names.");
            List<String> header = DelimitedData.parse(first, '\t', 1, cells);
            if (new HashSet<>(header).size() != header.size() || header.stream().anyMatch(String::isBlank)) {
                throw new IOException("Use unique nonblank per-cell column names.");
            }
            int sampleIndex = column(header, sampleColumn), typeIndex = column(header, typeColumn);
            int[] fields = new int[covariates.size()];
            for (int i = 0; i < fields.length; i++) fields[i] = column(header, covariates.get(i));
            long rowNumber = 1;
            for (String line; (line = reader.readLine()) != null;) {
                rowNumber++;
                if (line.isEmpty()) continue;
                List<String> row = DelimitedData.parse(line, '\t', rowNumber, cells);
                if (row.size() != header.size()) throw new IOException("Wrong number of fields in per-cell row " + rowNumber);
                String sample = row.get(sampleIndex), type = row.get(typeIndex);
                if (sample.isEmpty() || type.isEmpty()) { excluded++; continue; }
                if (type.equals("sample_id")) throw new IOException("Rename the cell type 'sample_id' to avoid a duplicate count-table header.");
                var values = new ArrayList<String>(fields.length);
                for (int field : fields) values.add(row.get(field));
                Sample group = samples.computeIfAbsent(sample, ignored -> new Sample(values));
                if (!values.equals(group.covariates)) {
                    throw new IOException("Conflicting covariates for sample '" + sample + "' at row " + rowNumber
                            + ". Supply one value per covariate and biological sample.");
                }
                group.counts.merge(type, 1L, Long::sum);
                cellTypes.add(type);
                retained++;
            }
        }
        if (retained == 0) throw new IOException("No cells have both a sample and a cell-type label.");
        List<String> types = ordered(cellTypes), ids = ordered(samples.keySet());
        try (var counts = Files.newBufferedWriter(results.resolve("counts.tsv"));
             var design = Files.newBufferedWriter(results.resolve("covariates.tsv"))) {
            writeLine(counts, "sample_id", types);
            writeLine(design, "sample_id", covariates);
            for (String id : ids) {
                Sample group = samples.get(id);
                counts.write(escape(id));
                for (String type : types) {
                    counts.write('\t');
                    counts.write(Long.toString(group.counts.getOrDefault(type, 0L)));
                }
                counts.write('\n');
                writeLine(design, id, group.covariates);
            }
        }
        if (excluded != 0) warnings.add("WARNING. Excluded " + excluded
                + " cell rows with an empty sample or cell-type label. Check missing annotations before modeling.");
        manifest.put("samples", ids.size());
        manifest.put("cell_types", types.size());
        manifest.put("retained_cell_rows", retained);
        manifest.put("excluded_missing_label_rows", excluded);
        manifest.put("covariate_columns", covariates);
    }

    private static int column(List<String> header, String name) throws IOException {
        int index = header.indexOf(name);
        if (index < 0) throw new IOException("No column named '" + name + "' in the per-cell table.");
        return index;
    }

    private static List<String> ordered(Collection<String> labels) {
        // Pandas orders ordinary Unicode string labels by code point. UTF-16 code-unit order differs above the BMP.
        return labels.stream().sorted((left, right) -> Arrays.compare(left.codePoints().toArray(),
                right.codePoints().toArray())).toList();
    }

    private static void writeLine(Writer writer, String first, List<String> fields) throws IOException {
        writer.write(escape(first));
        for (String value : fields) {
            writer.write('\t');
            writer.write(escape(value));
        }
        writer.write('\n');
    }

    private static String escape(String value) {
        return value.indexOf('\t') >= 0 || value.indexOf('"') >= 0 ? "\"" + value.replace("\"","\"\"") + "\"" : value;
    }
}
