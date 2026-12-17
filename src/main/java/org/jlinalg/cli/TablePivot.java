/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.MathContext;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** One name and one or more value columns, preserving source text except in explicit aggregations. */
final class TablePivot {
    private TablePivot() {}

    static void run(String mode, TableFrame data, Path dir, Map<String,String> opts,
                    Map<String,Object> meta, List<String> warnings) throws IOException {
        switch (mode) {
            case "longer" -> longer(data, dir, opts, meta);
            case "wider" -> wider(data, dir, opts, meta, warnings);
            default -> throw new IOException("Choose longer or wider");
        }
    }

    private static int[] positions(TableFrame data, List<String> names) throws IOException {
        int[] result = new int[names.size()];
        for (int i = 0; i < result.length; i++) result[i] = data.index(names.get(i));
        return result;
    }

    private static List<String> pick(List<String> row, int[] indices) {
        var values = new ArrayList<String>(indices.length);
        for (int i : indices) values.add(row.get(i));
        return values;
    }

    private static void checkNames(List<String> names) throws IOException {
        if (names.isEmpty() || names.stream().anyMatch(String::isBlank) ||
                new HashSet<>(names).size() != names.size()) {
            throw new IOException("Choose distinct, nonblank output names that do not collide with ID columns");
        }
    }

    private static void longer(TableFrame data, Path dir, Map<String,String> opts,
                               Map<String,Object> meta) throws IOException {
        if (!opts.containsKey("columns")) throw new IOException("Choose the columns to pivot with --columns A,B");
        List<String> measures = TableFrame.columns(opts.get("columns"));
        int[] values = positions(data, measures);
        var selected = new HashSet<>(measures);
        var ids = data.names().stream().filter(name -> !selected.contains(name)).toList();
        int[] indices = positions(data, ids);
        var names = new ArrayList<>(ids);
        names.add(opts.getOrDefault("names-to", "name"));
        names.add(opts.getOrDefault("values-to", "value"));
        checkNames(names);
        String vary = opts.getOrDefault("vary", "fastest");
        if (!Set.of("fastest", "slowest").contains(vary))
            throw new IOException("Choose --vary fastest or slowest");
        String drop = opts.getOrDefault("drop-na", "false");
        if (!Set.of("true", "false").contains(drop))
            throw new IOException("Choose --drop-na true or false");
        boolean rowMajor = vary.equals("fastest"), dropNA = drop.equals("true");
        int n = data.rows().size(), m = measures.size();
        var result = new ArrayList<List<String>>();
        long dropped = 0;
        // Fastest keeps each source row together. Slowest groups by measure as in melt.
        for (int outer = 0; outer < (rowMajor ? n : m); outer++) {
            for (int inner = 0; inner < (rowMajor ? m : n); inner++) {
                var row = data.rows().get(rowMajor ? outer : inner);
                int j = rowMajor ? inner : outer;
                String value = row.get(values[j]);
                if (dropNA && TableFrame.missing(value)) {
                    dropped++;
                    continue;
                }
                var out = pick(row, indices);
                out.add(measures.get(j));
                out.add(value);
                result.add(out);
            }
        }
        meta.put("columns", measures);
        meta.put("vary", vary);
        meta.put("drop_na", dropNA);
        meta.put("dropped_values", dropped);
        TableFrame.write(dir, names, result);
    }

    private static void wider(TableFrame data, Path dir, Map<String,String> opts,
                              Map<String,Object> meta, List<String> warnings) throws IOException {
        String name = opts.getOrDefault("names-from", "name");
        List<String> values = TableFrame.columns(opts.getOrDefault("values-from", "value"));
        int column = data.index(name);
        int[] measures = positions(data, values);
        if (values.contains(name)) throw new IOException("Choose distinct --names-from and --values-from columns");
        List<String> ids = opts.containsKey("id-cols")
                ? TableFrame.columns(opts.get("id-cols"))
                : data.names().stream().filter(s -> !s.equals(name) && !values.contains(s)).toList();
        if (ids.contains(name) || ids.stream().anyMatch(values::contains))
            throw new IOException("Exclude --names-from and --values-from from --id-cols");
        int[] indices = positions(data, ids);
        String op = opts.getOrDefault("aggregate", "error");
        if (!Set.of("error", "sum", "mean", "count").contains(op))
            throw new IOException("Choose --aggregate error, sum, mean or count");
        String fill = opts.getOrDefault("fill", "NA");

        // First appearance defines both axes, independently. A tuple key avoids delimiter collisions.
        var groups = new LinkedHashMap<List<String>,Map<String,Cell[]>>();
        var labels = new LinkedHashSet<String>();
        int repeats = 0;
        for (var row : data.rows()) {
            String label = row.get(column);
            labels.add(label);
            var cells = groups.computeIfAbsent(pick(row, indices), ignored -> new HashMap<>());
            var block = cells.get(label);
            if (block == null) {
                block = new Cell[measures.length];
                for (int i = 0; i < measures.length; i++) block[i] = new Cell();
                cells.put(label, block);
            } else {
                if (op.equals("error"))
                    throw new IOException("Duplicate ID and name combination. Add IDs or choose --aggregate sum, mean or count");
                repeats++;
            }
            for (int i = 0; i < measures.length; i++) block[i].add(row.get(measures[i]), op);
        }
        var names = new ArrayList<>(ids);
        // tidyr names_vary = "fastest" varies labels within each requested value column.
        for (String value : values) {
            for (String label : labels) names.add(values.size() == 1 ? label : value + "_" + label);
        }
        checkNames(names);
        if (repeats > 0)
            warnings.add("Combined " + repeats + " additional rows using " + op + ". Check the ID columns.");
        if (labels.contains("NA"))
            warnings.add("A missing name produced an NA column label. Check --names-from.");
        long filled = (long) groups.size() * labels.size() - (data.rows().size() - repeats);
        var result = new ArrayList<List<String>>(groups.size());
        for (var entry : groups.entrySet()) {
            var row = new ArrayList<String>(names.size());
            row.addAll(entry.getKey());
            for (int i = 0; i < measures.length; i++) {
                for (String label : labels) {
                    Cell[] block = entry.getValue().get(label);
                    row.add(block == null ? fill : block[i].result(op));
                }
            }
            result.add(row);
        }
        meta.put("id_columns", ids);
        meta.put("names_from", name);
        meta.put("values_from", String.join(",", values));
        meta.put("aggregate", op);
        meta.put("additional_rows_combined", repeats);
        meta.put("filled_cells", filled * measures.length);
        TableFrame.write(dir, names, result);
    }

    private static final class Cell {
        int count;
        String text;
        BigDecimal sum = BigDecimal.ZERO;
        boolean missing;

        void add(String value, String op) throws IOException {
            count++;
            if (op.equals("error")) text = value;
            else if (!op.equals("count")) {
                if (TableFrame.missing(value)) missing = true;
                else sum = sum.add(BigDecimal.valueOf(AnalysisFileSupport.number(value, "pivot value")));
            }
        }

        String result(String op) throws IOException {
            if (op.equals("error")) return text;
            if (op.equals("count")) return Integer.toString(count);
            if (missing) return "NA";
            double number = (op.equals("sum") ? sum
                    : sum.divide(BigDecimal.valueOf(count), MathContext.DECIMAL128)).doubleValue();
            if (!Double.isFinite(number)) throw new IOException("Nonfinite aggregate. Rescale the pivot values");
            return Double.toString(number);
        }
    }
}
