/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Conditional signature weights used in the P036 single-mutation analysis. */
final class HdpAttribution {
    private HdpAttribution() {}
    private record Matrix(List<String> signatures, Map<String,double[]> rows) {}

    private static Matrix matrix(Path path, String axis, List<String> desired) throws IOException {
        try (var in = FollowupSupport.textReader(path)) {
            String line = in.readLine();
            if (line == null) throw new IOException("Empty " + axis + " table");
            var header = Arrays.asList(line.split("\t", -1));
            if (header.size() < 2 || !header.get(0).equals(axis))
                throw new IOException("Expected " + axis + " followed by signature names");
            var labels = header.subList(1, header.size());
            if (labels.stream().anyMatch(String::isBlank) || new HashSet<>(labels).size() != labels.size())
                throw new IOException("Duplicate or blank signature label in " + path);
            if (desired == null) desired = List.copyOf(labels);
            if (desired.size() != labels.size() || !labels.containsAll(desired))
                throw new IOException("Profile and exposure signature labels differ");
            int[] column = desired.stream().mapToInt(k -> 1 + labels.indexOf(k)).toArray();
            var rows = new LinkedHashMap<String,double[]>();
            while ((line = in.readLine()) != null) {
                String[] fields = line.split("\t", -1);
                if (fields.length != header.size() || fields[0].isBlank() || rows.containsKey(fields[0]))
                    throw new IOException("Ragged row or invalid/duplicate " + axis + " in " + path);
                double[] weights = new double[column.length];
                for (int j = 0; j < column.length; j++) {
                    weights[j] = Double.parseDouble(fields[column[j]]);
                    if (!Double.isFinite(weights[j]) || weights[j] < 0)
                        throw new IOException("Expected finite nonnegative weights at " + fields[0] + "/" + desired.get(j));
                }
                rows.put(fields[0], weights);
            }
            if (rows.isEmpty()) throw new IOException("No " + axis + " rows in " + path);
            return new Matrix(desired, rows);
        }
    }
    private static boolean write(BufferedWriter out, String sample, String category,
                                 Matrix profiles, Matrix exposures) throws IOException {
        double[] profile = profiles.rows.get(category), exposure = exposures.rows.get(sample);
        if (profile == null || exposure == null) throw new IOException("Unknown sample or category: " + sample + " / " + category);
        double[] products = new double[profile.length];
        double sum = 0;
        boolean underflow = false;
        for (int i = 0; i < profile.length; i++) {
            products[i] = profile[i] * exposure[i];
            underflow |= products[i] == 0 && profile[i] > 0 && exposure[i] > 0;
            sum += products[i];
        }
        if (!Double.isFinite(sum) || underflow) {
            double maxLog = Double.NEGATIVE_INFINITY;
            for (int i = 0; i < products.length; i++) {
                products[i] = Math.log(profile[i]) + Math.log(exposure[i]);
                maxLog = Math.max(maxLog, products[i]);
            }
            sum = 0;
            for (int i = 0; i < products.length; i++) {
                products[i] = Math.exp(products[i] - maxLog);
                sum += products[i];
            }
        }
        out.write(sample);
        out.write('\t');
        out.write(category);
        for (double value : products) {
            out.write('\t');
            out.write(Double.toString(value / sum));
        }
        out.newLine();
        return sum > 0;
    }
    static Map<String,Object> run(Map<String,String> opts, Path products) throws IOException {
        Matrix profiles = matrix(Path.of(opts.get("profiles")), "category", null);
        Matrix exposures = matrix(Path.of(opts.get("exposures")), "sample", profiles.signatures);
        long rows = 0, undefined = 0;
        try (var out = Files.newBufferedWriter(products.resolve("probabilities.tsv"))) {
            out.write("sample\tcategory\t" + String.join("\t", profiles.signatures));
            out.newLine();
            if (opts.containsKey("observations")) {
                try (var obs = FollowupSupport.textReader(Path.of(opts.get("observations")))) {
                    if (!"sample\tcategory".equals(obs.readLine())) throw new IOException("Expected observation header sample<TAB>category");
                    for (String line; (line = obs.readLine()) != null;) {
                        String[] fields = line.split("\t", -1);
                        if (fields.length != 2) throw new IOException("Ragged observations row " + (rows + 2));
                        if (!write(out, fields[0], fields[1], profiles, exposures)) undefined++;
                        rows++;
                    }
                }
            } else {
                for (String sample : exposures.rows.keySet()) {
                    for (String category : profiles.rows.keySet()) {
                        if (!write(out, sample, category, profiles, exposures)) undefined++;
                        rows++;
                    }
                }
            }
        }
        return Map.of("rows", rows, "undefined_rows", undefined, "signatures", profiles.signatures,
                "warnings", undefined == 0 ? List.of() : List.of(undefined + " rows have zero total signature weight. Their probabilities are NaN. Check observed contexts, sample exposures and the signature profiles."));
    }
}
