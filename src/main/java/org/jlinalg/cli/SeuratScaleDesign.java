/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.differential.SeuratScaleData;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.SeuratGrouping.label;

/** Join by exact cell ID, then build separate designs using only levels observed in each split. */
final class SeuratScaleDesign {
    private final List<String> regress;
    private final Set<String> factors;
    private final String split;
    private final Map<String,String[]> metadata = new HashMap<>();
    private final List<String> cells;
    final Map<String,List<Integer>> populations = new LinkedHashMap<>();

    record Term(String field, String level, String reference) {}
    record Model(SeuratScaleData fit, List<Term> terms, int[] rows) {}

    SeuratScaleDesign(List<String> cells, Pin pin, Map<String,String> opts) throws IOException {
        this.cells = cells;
        regress = fields(opts, "regress");
        factors = Set.copyOf(fields(opts, "factors"));
        split = opts.containsKey("split-by") ? label(opts.get("split-by")) : null;
        if (!regress.containsAll(factors)) throw new IOException("List every --factors field in --regress");
        if (split != null && (split.equals("cell") || regress.contains(split)))
            throw new IOException("Choose a split field distinct from cell and regression variables");
        if (regress.isEmpty() && split == null) {
            if (pin != null) throw new IOException("Use --metadata with --regress or --split-by");
        } else {
            if (pin == null) throw new IOException("Supply --metadata with a cell column");
            var names = new ArrayList<>(regress);
            if (split != null) names.add(split);
            read(pin, names);
        }
        for (int i = 0; i < cells.size(); i++) {
            String id = cells.get(i);
            String[] data = metadata.get(id);
            if (pin != null && data == null) throw new IOException("Missing metadata for cell " + id);
            String name = split == null ? "all" : data[regress.size()];
            populations.computeIfAbsent(name, k -> new ArrayList<>()).add(i);
        }
        if (pin != null && metadata.size() != cells.size())
            throw new IOException("Metadata includes cells absent from expression. Match the input cells exactly");
    }

    private static List<String> fields(Map<String,String> opts, String key) throws IOException {
        if (!opts.containsKey(key)) return List.of();
        var fields = List.of(opts.get(key).split(",", -1));
        if (fields.contains("cell") || fields.size() != new HashSet<>(fields).size())
            throw new IOException("Supply unique --" + key + " fields other than cell");
        for (String field : fields) label(field);
        return fields;
    }

    private void read(Pin pin, List<String> names) throws IOException {
        try (var table = SeuratGrouping.open(pin.path(), "cell")) {
            for (String name : names) if (!table.getHeaderNames().contains(name))
                throw new IOException("Missing metadata column " + name);
            for (var row : table) {
                String id = label(field(row, "cell"));
                String[] data = new String[names.size()];
                if (metadata.put(id, data) != null) throw new IOException("Duplicate metadata for cell " + id);
                for (int j = 0; j < names.size(); j++) {
                    String name = names.get(j);
                    String value = label(field(row, name));
                    if (value.equals("NA") || value.equals("NaN") || value.equals("."))
                        throw new IOException("Missing " + name + " for cell " + id);
                    data[j] = value;
                }
            }
        }
    }

    Model model(String population, SeuratScaleData.Options options) throws IOException {
        int[] rows = populations.get(population).stream().mapToInt(Integer::intValue).toArray();
        List<Term> terms = new ArrayList<>();
        List<Map<String,Integer>> codes = new ArrayList<>();
        if (!regress.isEmpty()) terms.add(new Term("(Intercept)", ".", "."));
        for (int j = 0; j < regress.size(); j++) {
            String name = regress.get(j);
            if (!factors.contains(name)) {
                codes.add(Map.of());
                terms.add(new Term(name, ".", "."));
                continue;
            }
            var levels = new TreeSet<String>();
            for (int r : rows) levels.add(metadata.get(cells.get(r))[j]);
            if (levels.size() < 2)
                throw new IOException("Factor " + name + " needs two observed levels in split " + population);
            String baseline = levels.first();
            var indices = new HashMap<String,Integer>();
            for (String level : levels.tailSet(baseline, false)) {
                indices.put(level, terms.size() - 1);
                terms.add(new Term(name, level, baseline));
            }
            codes.add(indices);
        }
        int width = Math.max(0, terms.size() - 1);
        if (24L * rows.length * width > Runtime.getRuntime().maxMemory() / 3)
            throw new IOException("Covariate design exceeds memory budget. Check factor levels or increase -Xmx");
        double[][] design = new double[rows.length][width];
        for (int i = 0; i < rows.length; i++) {
            String[] data = metadata.get(cells.get(rows[i]));
            int offset = 0;
            for (int j = 0; j < regress.size(); j++) {
                var map = codes.get(j);
                if (map.isEmpty()) {
                    design[i][offset++] = number(data[j], regress.get(j));
                } else {
                    Integer column = map.get(data[j]);
                    if (column != null) design[i][column] = 1;
                    offset += map.size();
                }
            }
        }
        var fit = new SeuratScaleData(design, options, populations.size() > 1);
        return new Model(fit, List.copyOf(terms), rows);
    }
}
