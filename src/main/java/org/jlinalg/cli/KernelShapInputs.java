/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

final class KernelShapInputs {
    interface Input {
        List<String> features();
        List<String> outputs();
        List<String> samples();
        KernelShapRegression.Game game(String sample);
    }

    private record Table(List<String> columns, Map<String,double[]> rows) {}

    private static Table table(Path file, String key) throws IOException {
        try (var reader = FollowupSupport.textReader(file)) {
            String line = reader.readLine();
            if (line == null) throw new IOException("Empty " + file);
            var header = List.of(line.split("\t", -1));
            if (header.size() < 2 || !header.get(0).equals(key) || header.stream().anyMatch(String::isBlank)
                    || new HashSet<>(header).size() != header.size())
                throw new IOException("Require unique named columns beginning with " + key + " in " + file);
            Map<String,double[]> rows = new LinkedHashMap<>();
            int row = 1;
            while ((line = reader.readLine()) != null) {
                String[] f = line.split("\t", -1);
                row++;
                if (f.length != header.size() || f[0].isBlank()) throw new IOException("Incomplete " + file + " row " + row);
                double[] values = new double[f.length - 1];
                for (int j = 1; j < f.length; j++) values[j - 1] = FollowupSupport.finite(f[j], "value in " + file + " row " + row);
                if (rows.putIfAbsent(f[0],values) != null) throw new IOException("Duplicate " + key + " " + f[0] + " in " + file);
            }
            if (rows.isEmpty()) throw new IOException("No rows in " + file);
            return new Table(header.subList(1,header.size()), rows);
        }
    }

    static Input model(Path file, Path data, Path background, Path weights, String link) throws IOException {
        if (!Set.of("identity","logit").contains(link)) throw new IOException("--link must be identity or logit");
        Table x = table(data, "sample");
        Table bg = table(background, "sample");
        Table model = table(file, "feature");
        var names = new HashSet<>(x.columns);
        if (names.contains("(Intercept)") || !names.equals(new HashSet<>(bg.columns)))
            throw new IOException("Background and explained data require the same distinct feature names");
        names.add("(Intercept)");
        if (!model.rows.keySet().equals(names)) throw new IOException("The model must have (Intercept) and exactly one row per feature");
        double[] w = new double[bg.rows.size()];
        Arrays.fill(w,1);
        if (weights != null) {
            Table weight = table(weights, "sample");
            if (!weight.columns.equals(List.of("weight")) || !bg.rows.keySet().equals(weight.rows.keySet()))
                throw new IOException("Weights require exactly the background sample IDs and 'sample' and 'weight' columns");
            int i = 0;
            for (String id : bg.rows.keySet()) w[i++] = weight.rows.get(id)[0];
        }
        double total = 0;
        for (double v : w) {
            if (v < 0) throw new IOException("Negative background weight");
            total += v;
        }
        if (!Double.isFinite(total) || total <= 0) throw new IOException("Background weights need a finite positive sum");
        for (int i = 0; i < w.length; i++) w[i] /= total;
        int p = x.columns.size(), k = model.columns.size();
        double[][] coeff = new double[p][];
        double[][] rows = new double[w.length][p];
        double[] mu = new double[p];
        for (int j = 0; j < p; j++) {
            String f = x.columns.get(j);
            coeff[j] = model.rows.get(f);
            int col = bg.columns.indexOf(f);
            int i = 0;
            for (double[] r : bg.rows.values()) {
                rows[i][j] = r[col];
                mu[j] += w[i] * r[col];
                i++;
            }
        }
        double[] intercept = model.rows.get("(Intercept)");
        boolean probability = link.equals("logit");
        return new Input() {
            public List<String> features(){ return x.columns; }
            public List<String> outputs(){ return model.columns; }
            public List<String> samples(){ return List.copyOf(x.rows.keySet()); }
            public KernelShapRegression.Game game(String id) {
                double[] point = x.rows.get(id);
                return mask -> {
                    double[] value = new double[k];
                    // Expectation of an affine predictor can be evaluated on the weighted mean exactly.
                    int n = probability ? rows.length : 1;
                    for (int i = 0; i < n; i++) {
                        if (probability && w[i] == 0) continue;
                        double[] eta = intercept.clone();
                        for (int j = 0; j < p; j++) {
                            double val = mask[j] ? point[j] : (probability ? rows[i][j] : mu[j]);
                            for (int t = 0; t < k; t++) eta[t] += val * coeff[j][t];
                        }
                        for (int t = 0; t < k; t++) {
                            if (!Double.isFinite(eta[t])) throw new IllegalArgumentException("Nonfinite model margin for " + id);
                            value[t] += probability ? w[i] * logistic(eta[t]) : eta[t];
                        }
                    }
                    return value;
                };
            }
        };
    }

    private static double logistic(double x) {
        double v = Math.exp(-Math.abs(x));
        return x >= 0 ? 1 / (1 + v) : v / (1 + v);
    }

    /** Already background-averaged predictions permit arbitrary externally evaluated models. */
    static Input coalitions(Path features, Path file) throws IOException {
        List<String> names = Files.readAllLines(features);
        if (names.isEmpty() || names.stream().anyMatch(s -> s.isBlank() || s.contains("\t"))
                || new HashSet<>(names).size() != names.size())
            throw new IOException("Supply one unique feature name per line in --features, without a header");
        Map<String,Map<String,double[]>> samples = new LinkedHashMap<>();
        List<String> outputs;
        try (var reader = FollowupSupport.textReader(file)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Empty --coalitions table");
            var cols = List.of(header.split("\t",-1));
            if (cols.size() < 3 || !cols.subList(0,2).equals(List.of("sample","mask"))
                    || cols.stream().anyMatch(String::isBlank) || new HashSet<>(cols).size() != cols.size())
                throw new IOException("Require sample, mask and uniquely named output columns in --coalitions");
            outputs = cols.subList(2,cols.size());
            for (String line; (line = reader.readLine()) != null;) {
                String[] fields = line.split("\t",-1);
                if (fields.length != cols.size() || fields[0].isBlank()) throw new IOException("Incomplete coalition row");
                String mask = fields[1];
                if (mask.length() != names.size() || !mask.matches("[01]+")) throw new IOException("Invalid coalition mask " + mask);
                double[] v = new double[outputs.size()];
                for (int k = 0; k < v.length; k++) v[k] = FollowupSupport.finite(fields[k+2], "coalition value");
                if (samples.computeIfAbsent(fields[0], ignored -> new HashMap<>()).putIfAbsent(mask,v) != null)
                    throw new IOException("Duplicate coalition " + fields[0] + " " + mask);
            }
        }
        if (samples.isEmpty()) throw new IOException("No coalition rows");
        double[] baseline = null;
        for (var e : samples.entrySet()) {
            double[] zero = e.getValue().get("0".repeat(names.size()));
            if (zero == null || !e.getValue().containsKey("1".repeat(names.size())))
                throw new IOException("Both empty and full coalition predictions are required for " + e.getKey());
            if (baseline == null) baseline = zero;
            if (!Arrays.equals(baseline, zero)) throw new IOException("All samples must use the same background baseline");
        }
        return new Input() {
            public List<String> features(){ return names; }
            public List<String> outputs(){ return outputs; }
            public List<String> samples(){ return List.copyOf(samples.keySet()); }
            public KernelShapRegression.Game game(String id) {
                var values = samples.get(id);
                return mask -> {
                    StringBuilder bits = new StringBuilder(mask.length);
                    for (boolean on : mask) bits.append(on ? '1':'0');
                    String key = bits.toString();
                    double[] result = values.get(key);
                    if (result == null) throw new IllegalArgumentException("Missing coalition " + key + " for " + id
                            + ". Supply its background-averaged prediction on the same output scale");
                    return result;
                };
            }
        };
    }
}
