/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;

record GamlssData(List<Row> rows, List<String> groups, List<String> predictors,
                  List<String> scalePredictors, boolean byGroup, boolean all, String baseline) {
    record Row(String id, String group, double y, boolean event, double[] x, double[] z) {}
    record Design(double[][] x, List<String> terms) {}

    private static boolean flag(Map<String,String> options, String key) throws IOException {
        return switch (options.getOrDefault(key, "false")) {
            case "true" -> true;
            case "false" -> false;
            default -> throw new IOException("Use true or false for --" + key);
        };
    }

    private static List<String> columns(Map<String,String> opts, String key) throws IOException {
        return opts.containsKey(key) ? StudyStatsTable.names(opts.get(key)) : List.of();
    }

    private static boolean missing(String value) {
        return value.equals("NA") || value.equals(".") || value.isBlank();
    }

    static GamlssData read(Path input, String family, Map<String,String> opts) throws IOException {
        boolean survival = family.equals("logno-rc");
        String response = required(opts, "response");
        String event = survival ? required(opts, "event") : null;
        String group = opts.get("group"), id = opts.get("id");
        boolean byGroup = flag(opts, "sigma-group"), all = flag(opts, "refit-all");
        if (group == null && (byGroup || all || opts.containsKey("reference")))
            throw new IOException("Supply --group for group contrasts or group-specific scales");
        var linear = columns(opts, "predictors");
        var logs = columns(opts, "log-predictors");
        var scale = columns(opts, "sigma-predictors");
        var reserved = new HashSet<String>();
        for (String name : new String[]{response, event, group, id}) {
            if (name != null && (!reserved.add(name) || name.isBlank()))
                throw new IOException("Use distinct response, event, group and ID columns");
        }
        var selected = new LinkedHashSet<>(reserved);
        for (var list : List.of(linear, logs)) for (String name : list)
            if (!selected.add(name)) throw new IOException("Duplicate model column " + name);
        for (String name : scale) {
            if (reserved.contains(name)) throw new IOException("Invalid scale column " + name);
            selected.add(name);
        }
        var predictors = new ArrayList<>(linear);
        for (String name : logs) predictors.add("log(" + name + ")");
        var rows = new ArrayList<Row>();
        var groups = new LinkedHashSet<String>();
        var ids = new HashSet<String>();
        Set<String> informative = new HashSet<>();
        try (var table = open(input, selected.toArray(String[]::new))) {
            for (var row : table) {
                String key = id == null ? Integer.toString(rows.size() + 1) : field(row, id);
                if (!ids.add(key) || missing(key)) throw new IOException("Missing or duplicate ID at row " + row.getRecordNumber());
                String label = group == null ? "" : field(row, group);
                if (group != null && missing(label)) throw new IOException("Missing group for " + key);
                groups.add(label);
                double y = number(field(row, response), response);
                if (survival ? y <= 0 : y < 0 || Math.rint(y) != y)
                    throw new IOException((survival ? "Require positive time" : "Require nonnegative integer counts") + " for " + key);
                double status = survival ? number(field(row, event), event) : 1;
                if (status != 0 && status != 1) throw new IOException("Use event 1 or right censoring 0 for " + key);
                if (status == 1 && y > 0) informative.add(label);
                double[] x = new double[predictors.size()], z = new double[scale.size()];
                int i = 0;
                for (String name : linear) x[i++] = number(field(row, name), name);
                for (String name : logs) {
                    double value = number(field(row, name), name);
                    if (value <= 0) throw new IOException("Expected positive " + name + " before taking logs");
                    x[i++] = Math.log(value);
                }
                i = 0;
                for (String name : scale) z[i++] = number(field(row, name), name);
                rows.add(new Row(key, label, y, status == 1, x, z));
            }
        }
        if (rows.isEmpty()) throw new VariantScoreAnalysis.Unavailable("Supply observations");
        if (!informative.containsAll(groups)) {
            if (survival) throw new VariantScoreAnalysis.Unavailable("Each modeled group needs observed events");
            throw new IOException("Each modeled group needs a positive count");
        }
        if (group != null && groups.size() < 2) throw new IOException("Remove --group or supply at least two levels");
        String first = opts.getOrDefault("reference", groups.iterator().next());
        if (!groups.contains(first)) throw new IOException("Unknown reference group " + first);
        int q = family.equals("poisson") ? 0 : (byGroup ? groups.size() : 1) + scale.size();
        if (rows.size() <= groups.size() + predictors.size() + q)
            throw new VariantScoreAnalysis.Unavailable("Supply more observations than model coefficients");
        return new GamlssData(rows, List.copyOf(groups), predictors, scale, byGroup, all, first);
    }

    Design design(boolean scale, String ref) throws IOException {
        var labels = scale && !byGroup ? List.<String>of() : groups.stream().filter(g -> !g.equals(ref)).toList();
        var terms = new ArrayList<String>();
        terms.add("(Intercept)");
        for (String group : labels) terms.add("group:" + group);
        terms.addAll(scale ? scalePredictors : predictors);
        if (new HashSet<>(terms).size() != terms.size()) throw new IOException("Ambiguous predictor names");
        var x = new double[rows.size()][terms.size()];
        for (int i = 0; i < rows.size(); i++) {
            var row = rows.get(i);
            x[i][0] = 1;
            for (int j = 0; j < labels.size(); j++) x[i][j + 1] = row.group.equals(labels.get(j)) ? 1 : 0;
            double[] values = scale ? row.z : row.x;
            System.arraycopy(values, 0, x[i], labels.size() + 1, values.length);
        }
        return new Design(x, terms);
    }
}
