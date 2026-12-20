/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;

/** Observed Seurat category combinations and file-order cell assignments. */
record SeuratGrouping(List<String> fields, List<String> cells, List<List<String>> keys,
                      List<String> names, int[] sizes, int[] assignment) {
    private static final Comparator<String> BYTE_ORDER = (x, y) -> Arrays.compareUnsigned(
            x.getBytes(StandardCharsets.UTF_8), y.getBytes(StandardCharsets.UTF_8));

    // The project's ordinary TDF reader trims unquoted whitespace. Here that
    // could turn distinct groups or cell IDs into one category before validation.
    static org.apache.commons.csv.CSVParser open(Path file, String... required) throws IOException {
        var parser = org.apache.commons.csv.CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false)
                .setTrim(false).setHeader().setSkipHeaderRecord(true).get().parse(FollowupSupport.textReader(file));
        try {
            var names = parser.getHeaderNames();
            for (var name : names) label(name);
            if (new HashSet<>(names).size() != names.size() || !names.containsAll(List.of(required)))
                throw new IOException("Check " + file + " for unique columns including " + Arrays.toString(required));
            return parser;
        } catch (IOException | RuntimeException e) {
            parser.close();
            throw e;
        }
    }

    static String label(String x) throws IOException {
        if (x.isBlank() || !x.equals(x.strip()) || x.chars().anyMatch(Character::isISOControl))
            throw new IOException("Supply nonblank names without control characters or surrounding spaces");
        return x;
    }

    static SeuratGrouping read(Pin metadata, String by, Pin levels, boolean dots, List<String> warnings)
            throws IOException {
        var fields = List.of(by.split(",", -1));
        if (fields.isEmpty() || fields.size() != new HashSet<>(fields).size()
                || fields.stream().anyMatch(v -> v.isBlank() || Set.of("cell", "cells", "source_group").contains(v)))
            throw new IOException("Use distinct --group-by fields. Reserve cell, source_group and cells for identifiers and totals");
        if (dots && fields.size() != 1)
            throw new IOException("Supply a single --group-by field for DotPlot, combining labels in the metadata if needed");
        var header = new ArrayList<>(fields);
        header.add("cell");
        var cells = new LinkedHashSet<String>();
        var perCell = new ArrayList<List<String>>();
        var combinations = new LinkedHashMap<List<String>,Integer>();
        int skipped = 0;
        try (var table = open(metadata.path(), header.toArray(String[]::new))) {
            for (var row : table) {
                String cell = label(AnalysisFileSupport.field(row, "cell"));
                if (!cells.add(cell)) throw new IOException("Duplicate cell in metadata. Check row " + row.getRecordNumber());
                var key = new ArrayList<String>();
                for (String field : fields) {
                    String v = label(AnalysisFileSupport.field(row, field));
                    if (!dots && v.contains(":"))
                        throw new IOException("Resolve colons in labels before Seurat interaction naming. Check " + field);
                    key.add(v);
                }
                if (key.contains("NA")) {
                    if (dots) throw new IOException("Supply complete group annotations for plots. Check row " + row.getRecordNumber());
                    skipped++;
                    perCell.add(null);
                } else {
                    var frozen = List.copyOf(key);
                    combinations.merge(frozen, 1, Integer::sum);
                    perCell.add(frozen);
                }
            }
        }
        if (combinations.isEmpty()) throw new IOException("No cells with complete group labels");
        if (skipped > 0) warnings.add("WARNING. Omitted " + skipped
                + " cells with NA in grouping metadata. Verify complete cases before analysis.");
        var ranks = new ArrayList<Map<String,Integer>>();
        for (int f = 0; f < fields.size(); f++) ranks.add(new LinkedHashMap<>());
        if (levels != null) {
            try (var table = open(levels.path(), "field", "level")) {
                for (var row : table) {
                    String field = AnalysisFileSupport.field(row, "field");
                    int f = fields.indexOf(field);
                    if (f < 0) throw new IOException("Unknown field in factor order " + field);
                    String level = label(AnalysisFileSupport.field(row, "level"));
                    var rank = ranks.get(f);
                    if (rank.putIfAbsent(level, rank.size()) != null)
                        throw new IOException("Duplicate factor level in " + field);
                }
            }
        }
        var active = new ArrayList<Integer>();
        for (int f = 0; f < fields.size(); f++) {
            var seen = new TreeSet<>(BYTE_ORDER);
            for (var key : combinations.keySet()) seen.add(key.get(f));
            var rank = ranks.get(f);
            if (rank.isEmpty()) for (String v : seen) rank.put(v, rank.size());
            if (!rank.keySet().containsAll(seen))
                throw new IOException("Include all observed levels for " + fields.get(f) + " in --levels");
            if (dots || rank.size() > 1) active.add(f);
            else warnings.add("WARNING. " + fields.get(f)
                    + " has one observed level. Seurat ignores it when naming pseudobulk columns.");
        }
        if (!dots && combinations.size() == 1 && !active.isEmpty())
            throw new IOException("Only one combination of the declared levels is observed. "
                    + "Seurat cannot construct this category matrix. Drop unused levels explicitly");
        var keys = new ArrayList<>(combinations.keySet());
        keys.sort((left, right) -> {
            for (int f : active) {
                var r = ranks.get(f);
                int cmp = Integer.compare(r.get(left.get(f)), r.get(right.get(f)));
                if (cmp != 0) return cmp;
            }
            return 0;
        });
        var names = new LinkedHashSet<String>();
        var groupIds = new HashMap<List<String>,Integer>();
        int[] sizes = new int[keys.size()];
        boolean renamed = false;
        for (int g = 0; g < keys.size(); g++) {
            var key = keys.get(g);
            groupIds.put(key, g);
            sizes[g] = combinations.get(key);
            String name;
            if (dots) name = key.get(0);
            else {
                var parts = new StringJoiner("_");
                for (int f : active) {
                    String value = key.get(f);
                    renamed |= value.contains("_");
                    parts.add(value.replace('_', '-'));
                }
                name = active.isEmpty() ? "all" : parts.toString();
                if (!name.matches("(?:[A-Za-z]|\\.[^0-9]).*")) {
                    name = "g" + name;
                    renamed = true;
                }
            }
            if (!names.add(name) || (!dots && name.equals("gene")))
                throw new IOException("Name collision after Seurat labeling. Rename ambiguous categories and rerun");
        }
        if (renamed) warnings.add("WARNING. Seurat replaces category underscores with dashes and prefixes "
                + "nonstandard leading characters with g. See groups.tsv for original labels.");
        int[] assignment = new int[cells.size()];
        for (int c = 0; c < assignment.length; c++) {
            var key = perCell.get(c);
            assignment[c] = key == null ? -1 : groupIds.get(key);
        }
        return new SeuratGrouping(fields, List.copyOf(cells), keys, List.copyOf(names), sizes, assignment);
    }

    void write(Path dir) throws IOException {
        var header = new ArrayList<>(List.of("group", "cells"));
        for (String field : fields) header.add(field.equals("group") ? "source_group" : field);
        try (var table = VariantScoreAnalysis.output(dir, "groups.tsv", header.toArray(String[]::new))) {
            for (int g = 0; g < keys.size(); g++) {
                var row = new ArrayList<Object>(List.of(names.get(g), sizes[g]));
                row.addAll(keys.get(g));
                table.printRecord(row.toArray());
            }
        }
    }
}
