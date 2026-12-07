/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;

/** P035's arithmetic mean of the two separately adjusted cell-type results. */
final class MagmaCelltypingCombined {
    private MagmaCelltypingCombined() {}
    private static final String KEYS = "stage\tdataset\tregion\tcell_class\tcell_type\tfactor";

    private static Map<List<String>,Double> read(Path path) throws IOException {
        var values = new LinkedHashMap<List<String>,Double>();
        try (var reader = FollowupSupport.textReader(path)) {
            if (!(KEYS + "\tfdr").equals(reader.readLine()))
                throw new IOException("Expected tab-separated header " + KEYS + "\tfdr in " + path);
            for (String line; (line = reader.readLine()) != null;) {
                String[] fields = line.split("\t",-1);
                if (fields.length != 7) throw new IOException("Expected seven fields in " + path);
                var key = List.copyOf(Arrays.asList(fields).subList(0,6));
                if (key.stream().anyMatch(String::isBlank)) throw new IOException("Incomplete result key in " + path);
                double value = Double.NaN;
                if (!fields[6].equals("NA") && !fields[6].isBlank()) {
                    value = Double.parseDouble(fields[6]);
                    if (!Double.isFinite(value) || value < 0 || value > 1) throw new IOException("Invalid FDR for " + key);
                }
                if (values.putIfAbsent(key,value) != null) throw new IOException("Duplicate result key " + key + " in " + path);
            }
        }
        if (values.isEmpty()) throw new IOException("Empty results in " + path);
        return values;
    }

    private static String number(double value) { return Double.isNaN(value) ? "NA" : Double.toString(value); }

    static Map<String,Object> run(Map<String,String> opts, Path out, Map<String,String> hashes,
                                  List<String> warnings) throws IOException {
        var magma = read(MagmaCelltypingNative.input(opts,"magma",hashes));
        var ewce = read(MagmaCelltypingNative.input(opts,"ewce",hashes));
        var keys = new LinkedHashSet<>(magma.keySet());
        keys.addAll(ewce.keySet());
        int pairs = 0;
        try (var writer = Files.newBufferedWriter(out.resolve("combined.tsv"))) {
            writer.write(KEYS + "\tmagma_fdr\tewce_fdr\taverage_fdr\n");
            for (var key : keys) {
                double a = magma.getOrDefault(key,Double.NaN), b = ewce.getOrDefault(key,Double.NaN);
                double average = (a + b) / 2;
                if (Double.isFinite(average)) pairs++;
                writer.write(String.join("\t",key) + "\t" + number(a) + "\t" + number(b) + "\t" + number(average) + "\n");
            }
        }
        if (pairs == 0) throw new IOException("No matching result keys with both adjusted probabilities");
        if (pairs < keys.size()) warnings.add((keys.size()-pairs) + " result keys lack a paired FDR. Their averages are NA. Inspect the method tables and their region and factor labels.");
        return Map.of("magma_rows",magma.size(),"ewce_rows",ewce.size(),"complete_pairs",pairs,
                "union_keys",keys.size(),"summary","Arithmetic mean of two separately adjusted probabilities as reported in P035");
    }
}
