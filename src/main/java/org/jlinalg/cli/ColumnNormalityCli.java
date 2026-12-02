/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;
import org.jlinalg.stats.ColumnNormality;
import static org.jlinalg.cli.FollowupSupport.*;

final class ColumnNormalityCli {
    private ColumnNormalityCli() {}
    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.equals(args, new String[]{"--help"})) {
            out.println("column-normality --input TABLE.tsv --value COLUMN [--group COLUMN] "
                + "[--tests dagostino,anderson,shapiro,lilliefors] --out NEW_DIR");
            out.println("Supply finite observations or precomputed model residuals. Tests run within each group. "
                + "See results.tsv and WARNINGS.md for every requested test.");
            return 0;
        }
        try {
            var opts = options(args, Set.of("input","value","group","tests","out"));
            var tests = new LinkedHashSet<ColumnNormality.Test>();
            for (String name : opts.getOrDefault("tests","dagostino,anderson,shapiro,lilliefors").split(",",-1)) {
                if (!tests.add(ColumnNormality.Test.parse(name))) throw new IllegalArgumentException("Duplicate test " + name);
            }
            Path input = Path.of(required(opts,"input"));
            List<String> warnings = new ArrayList<>();
            transaction(opts,"column-normality",(dir,manifest) -> {
                String before = hash(input);
                var table = DelimitedData.read(input);
                if (!hash(input).equals(before)) throw new IllegalArgumentException("Input changed during reading");
                int valueCol = table.column(required(opts,"value"));
                int groupCol = opts.containsKey("group") ? table.column(required(opts,"group")) : -1;
                if (valueCol == groupCol) throw new IllegalArgumentException("Choose separate value and group columns");
                var groups = new LinkedHashMap<String,List<Double>>();
                for (String[] row : table.rows()) {
                    String group = groupCol < 0 ? "all" : row[groupCol];
                    if (group.isBlank()) throw new IllegalArgumentException("Every observation needs a group");
                    groups.computeIfAbsent(group,k -> new ArrayList<>()).add(finite(row[valueCol],"observation in " + group));
                }
                try (var writer = Files.newBufferedWriter(dir.resolve("results.tsv"))) {
                    row(writer,new String[]{"group","n","test","statistic_name","statistic","p_relation","p_value","status","required_action"});
                    for (var group : groups.entrySet()) {
                        double[] x = group.getValue().stream().mapToDouble(Double::doubleValue).toArray();
                        for (var test : tests) {
                            String[] fields = {group.getKey(),Integer.toString(x.length),test.option,test.statistic,"","","","OK",""};
                            try {
                                var result = ColumnNormality.evaluate(test,x);
                                fields[4] = Double.toString(result.statistic());
                                fields[5] = result.relation();
                                fields[6] = Double.toString(result.probability());
                            } catch (IllegalArgumentException invalid) {
                                fields[7] = "UNAVAILABLE";
                                fields[8] = invalid.getMessage();
                                warnings.add(group.getKey() + " / " + test.option + " — " + fields[8]);
                            }
                            row(writer,fields);
                        }
                    }
                }
                manifest.put("table_sha256",before);
                manifest.put("observation_count",table.rows().size());
                manifest.put("group_count",groups.size());
                manifest.put("unavailable_tests",warnings.size());
                Files.writeString(dir.resolve("WARNINGS.md"),warnings.isEmpty() ? "All requested tests returned a result.\n"
                    : "Some requested tests could not be calculated. Inspect these rows before using the results.\n\n" + String.join("\n",warnings) + "\n");
            });
            if (!warnings.isEmpty()) {
                err.println("WARNING: " + warnings.size() + " group/test results unavailable. Inspect WARNINGS.md in " + opts.get("out"));
                return 2;
            }
            out.println("Saved normality results in " + opts.get("out"));
            return 0;
        } catch (Exception e) {
            err.println("ERROR: " + e.getMessage() + ". Check the input and rerun in a new output directory.");
            return 2;
        }
    }
}
