/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** One declared gene universe, one or more statistics, and literal set membership. */
record LimmaGeneSets(List<String> labels, double[][] columns, Map<String,int[]> sets) {
    private static String id(String value, String what) throws IOException {
        if (value.isBlank() || !value.equals(value.strip()) || value.indexOf('\ufffd') >= 0
                || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Check " + what + " for blank, padded or invalid identifiers");
        return value;
    }

    static LimmaGeneSets read(Pin stats, Pin membership) throws IOException {
        var genes = new HashMap<String,Integer>();
        var data = new ArrayList<double[]>();
        List<String> names;
        try (var table = open(stats.path(), "feature_id")) {
            var header = table.getHeaderNames();
            if (header.size() < 2 || !"feature_id".equals(header.get(0)))
                throw new IOException("Start --statistics with feature_id then named numeric columns");
            names = List.copyOf(header.subList(1, header.size()));
            for (String name : names) id(name, "statistic name");
            for (var row : table) {
                String key = id(field(row, "feature_id"), "feature_id");
                if (genes.putIfAbsent(key, genes.size()) != null)
                    throw new IOException("Duplicate feature_id " + key);
                double[] values = new double[names.size()];
                for (int j = 0; j < values.length; j++) {
                    String text = field(row, names.get(j));
                    try {
                        BigDecimal decimal = new BigDecimal(text);
                        values[j] = decimal.doubleValue();
                        if (!Double.isFinite(values[j]) || (values[j] == 0 && decimal.signum() != 0))
                            throw new NumberFormatException();
                    } catch (NumberFormatException ex) {
                        throw new IOException("Supply finite, representable statistics at row "
                                + row.getRecordNumber() + " in " + names.get(j));
                    }
                }
                data.add(values);
            }
        }
        if (data.size() < 2) throw new IOException("Supply at least two distinct features in the universe");
        var groups = new LinkedHashMap<String,LinkedHashSet<Integer>>();
        try (var table = open(membership.path(), "set_id", "feature_id")) {
            if (!table.getHeaderNames().equals(List.of("set_id", "feature_id")))
                throw new IOException("Use exactly set_id and feature_id in --gene-sets");
            for (var row : table) {
                String name = id(field(row, "set_id"), "set_id");
                String key = id(field(row, "feature_id"), "feature_id");
                Integer index = genes.get(key);
                if (index == null) throw new IOException("Outside the declared universe at " + name + " / " + key);
                if (!groups.computeIfAbsent(name, k -> new LinkedHashSet<>()).add(index))
                    throw new IOException("Duplicate membership at " + name + " / " + key);
            }
        }
        if (groups.isEmpty()) throw new IOException("Supply at least one membership");
        var selected = new LinkedHashMap<String,int[]>();
        groups.forEach((name, indices) -> selected.put(name, indices.stream().mapToInt(Integer::intValue).toArray()));
        double[][] columns = new double[names.size()][genes.size()];
        for (int i = 0; i < data.size(); i++)
            for (int j = 0; j < columns.length; j++) columns[j][i] = data.get(i)[j];
        return new LimmaGeneSets(names, columns, selected);
    }
}
