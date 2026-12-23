/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.*;
import org.jlinalg.xwas.LdscHeritability;
import org.jlinalg.xwas.StratifiedLdsc;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** One ordered SNP population shared by a prespecified set of conditional regressions. */
record LdscSegPanel(List<Model> models, double[] z, double[] n, double[] weights, List<double[]> scores) {
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false)
            .setIgnoreEmptyLines(false).get();
    private static final List<String> FIXED = List.of("SNP", "Z", "N", "weight_ld_score");
    private static final long MAX_PANEL_CELLS = 32_000_000;

    record Column(String name, int index, double count, String role) {}
    record Model(String name, List<Column> columns) {
        double[] counts() { return columns.stream().mapToDouble(Column::count).toArray(); }
    }

    double[][] design(Model model) {
        int[] columns = model.columns().stream().mapToInt(Column::index).toArray();
        double[][] x = new double[z.length][columns.length];
        for (int i = 0; i < x.length; i++) {
            double[] row = scores.get(i);
            for (int j = 0; j < columns.length; j++) x[i][j] = row[columns[j]];
        }
        return x;
    }

    static String label(String value, String field) throws IOException {
        if (value.isBlank() || !value.equals(value.strip()) || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Check blank, control or padded " + field);
        return value;
    }

    private static Map<String,Column> columns(Path file) throws IOException {
        Map<String,Column> map = new LinkedHashMap<>();
        try (var table = open(file, TSV, "annotation", "M", "role")) {
            if (table.getHeaderNames().size() != 3) throw new IOException("Use only annotation, M and role in --counts");
            for (var row : table) {
                String name = label(field(row, "annotation"), "annotation");
                String role = field(row, "role");
                double m = number(field(row, "M"), "M for " + name);
                if (FIXED.contains(name) || name.contains(",") || name.equals("-") || map.containsKey(name))
                    throw new IOException("Duplicate or reserved annotation " + name);
                if (!(m > 0) || !Set.of("target", "control", "baseline").contains(role))
                    throw new IOException("Supply positive reference M and role target, control or baseline for " + name);
                map.put(name, new Column(name, map.size(), m, role));
            }
        }
        return map;
    }

    private static Column find(Map<String,Column> map, String name, String role) throws IOException {
        Column col = map.get(name);
        if (col == null || !col.role().equals(role))
            throw new IOException("Declare " + name + " as " + role + " in --counts");
        return col;
    }

    private static List<Model> models(Path file, Map<String,Column> map) throws IOException {
        var baseline = map.values().stream().filter(c -> c.role().equals("baseline")).toList();
        if (baseline.isEmpty()) throw new IOException("Declare the shared baseline annotations");
        var used = new HashSet<>(baseline);
        Set<String> names = new HashSet<>();
        List<Model> models = new ArrayList<>();
        try (var table = open(file, TSV, "name", "target", "controls")) {
            if (table.getHeaderNames().size() != 3) throw new IOException("Use only name, target and controls in --tests");
            for (var row : table) {
                String name = label(field(row, "name"), "test name");
                if (!names.add(name)) throw new IOException("Duplicate test name " + name);
                var target = find(map, field(row, "target"), "target");
                if (!used.add(target)) throw new IOException("Repeated target " + target.name());
                var columns = new LinkedHashSet<Column>();
                columns.add(target);
                String controls = field(row, "controls");
                if (!controls.equals("-")) {
                    for (String control : controls.split(",", -1))
                        if (!columns.add(find(map, control, "control")))
                            throw new IOException("Duplicate control " + control + " for " + name);
                }
                columns.addAll(baseline);
                if (columns.size() > StratifiedLdsc.MAXIMUM_ANNOTATIONS)
                    throw new IOException("Too many annotations in model " + name);
                used.addAll(columns);
                models.add(new Model(name, List.copyOf(columns)));
            }
        }
        if (models.isEmpty()) throw new IOException("Supply the complete test panel");
        for (Column c : map.values()) if (!used.contains(c))
            throw new IOException("Unused " + c.role() + " " + c.name() + ". Check the complete panel");
        return models;
    }

    static LdscSegPanel read(Path scores, Path counts, Path tests) throws IOException {
        var map = columns(counts);
        var models = models(tests, map);
        int widest = models.stream().mapToInt(m -> m.columns().size()).max().orElseThrow();
        List<String> header = new ArrayList<>(FIXED);
        header.addAll(map.keySet());
        List<double[]> values = new ArrayList<>();
        Set<String> ids = new HashSet<>();
        double[] z = new double[1024], n = new double[1024], weights = new double[1024];
        try (var table = open(scores, TSV, FIXED.toArray(String[]::new))) {
            if (!table.getHeaderNames().equals(header))
                throw new IOException("Use SNP, Z, N, weight_ld_score then all scores in --counts order");
            for (var row : table) {
                int i = values.size();
                if (i >= LdscHeritability.MAXIMUM_ROWS || (i+1L)*map.size() > MAX_PANEL_CELLS
                        || (i+1L)*widest > StratifiedLdsc.MAXIMUM_DESIGN_CELLS)
                    throw new IOException("Panel exceeds complete input capacity. No rows were truncated");
                String snp = label(field(row, "SNP"), "SNP");
                if (!ids.add(snp)) throw new IOException("Duplicate SNP " + snp);
                if (i == z.length) {
                    z = Arrays.copyOf(z, 2*i);
                    n = Arrays.copyOf(n, 2*i);
                    weights = Arrays.copyOf(weights, 2*i);
                }
                z[i] = number(field(row, "Z"), "Z for " + snp);
                n[i] = number(field(row, "N"), "N for " + snp);
                weights[i] = number(field(row, "weight_ld_score"), "weight_ld_score for " + snp);
                double[] data = new double[map.size()];
                for (Column col : map.values())
                    data[col.index()] = number(field(row, col.name()), col.name() + " for " + snp);
                values.add(data);
            }
        }
        int size = values.size();
        if (size == 0) throw new IOException("No SNPs in --scores");
        return new LdscSegPanel(models, Arrays.copyOf(z, size), Arrays.copyOf(n, size),
                Arrays.copyOf(weights, size), values);
    }
}
