/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;
import java.util.zip.GZIPOutputStream;

/** Cross-check the three files written by the IntOGen v2023 CBaSE script before handing off to fit. */
final class IntogenCbaseResults {
    private IntogenCbaseResults() {}

    private static final String HEADER = "gene\tp_pos\tq_pos\tmis_obs\tnon_obs\tsyn_obs";
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final Map<String,Integer> MODELS = Map.of(
            "Gamma(a,b): [a,b] =", 1,
            "InverseGamma(a,b): [a,b] =", 2,
            "w Exp(t) + (1-w) InverseGamma(a,b): [a,b,t,w] =", 4,
            "w Gamma(a,b) + (1-w) InverseGamma(g,d): [a,b,g,d,w] =", 6);

    private record Fit(int model, List<Double> parameters, double objective, Path estimates) {}
    private record Row(String gene, double p, double q) {}

    static Map<String,Object> collect(Path work, Path products, int expectedModel, List<String> warnings)
            throws IOException {
        if (expectedModel != 2 && expectedModel != 4 && expectedModel != 6)
            throw new IOException("Unknown CBaSE burden model " + expectedModel);
        Path output = required(work, "q_values_output.txt");
        Path prep = required(work, "output_data_preparation.txt");
        List<String> table = Files.readAllLines(output, StandardCharsets.UTF_8);
        if (table.size() < 3 || !HEADER.equals(table.get(1)))
            throw new IOException("CBaSE returned an empty table or an unexpected q_values_output.txt header");
        Fit fit = fit(work, table.get(0), expectedModel);
        Map<String,int[]> input = observed(required(work, "cohort.tsv"));
        Map<String,int[]> counts = preparation(prep, input);
        if (counts.size() != table.size() - 2)
            throw new IOException("CBaSE gene count differs between data preparation and selection results");

        List<Row> results = new ArrayList<>(counts.size());
        for (int i = 2; i < table.size(); i++) {
            String[] row = fields(table.get(i), 6, "selection results");
            int[] expected = counts.remove(row[0]);
            if (expected == null) throw new IOException("Unexpected or duplicate CBaSE result for " + row[0]);
            checkCounts(row, 3, expected);
            results.add(new Row(row[0], probability(row[1]), probability(row[2])));
        }
        verifyBh(results);

        // Reproduce tail -n+2 | gzip, including the original precision, row order and line endings.
        byte[] bytes = Files.readAllBytes(output);
        int cut = 0;
        while (cut < bytes.length && bytes[cut] != '\n') cut++;
        if (cut == bytes.length || bytes[bytes.length-1] != '\n')
            throw new IOException("CBaSE result is truncated or missing a line terminator");
        Files.write(products.resolve("cbase-model.txt"), Arrays.copyOf(bytes, cut+1), StandardOpenOption.CREATE_NEW);
        Files.copy(fit.estimates, products.resolve(fit.estimates.getFileName()));
        Files.copy(prep, products.resolve(prep.getFileName()));
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(products.resolve("cbase.tsv.gz"),
                StandardOpenOption.CREATE_NEW))) {
            gzip.write(bytes, cut+1, bytes.length-cut-1);
        }
        boolean fallback = fit.model != expectedModel;
        if (fallback) warnings.add("CBaSE retried with Gamma model 1 after model " + expectedModel
                + " failed. Review the fitted model and diagnostic log before using these probabilities.");
        return Map.of("model",fit.model, "expected_model",expectedModel, "fallback",fallback, "genes",results.size(),
                "parameters",fit.parameters, "negative_log_likelihood",fit.objective, "warnings",warnings);
    }

    private static Path required(Path dir, String name) throws IOException {
        Path path = dir.resolve(name);
        if (!Files.isRegularFile(path, LinkOption.NOFOLLOW_LINKS) || Files.size(path) == 0)
            throw new IOException("CBaSE did not produce a usable " + name + ". Inspect the upstream diagnostics");
        return path;
    }

    private static Fit fit(Path work, String metadata, int expectedModel) throws IOException {
        String[] fields = fields(metadata, 2, "model line");
        Integer model = MODELS.get(fields[0]);
        String raw = fields[1];
        if (model == null || model != expectedModel && model != 1 || !raw.startsWith("[") || !raw.endsWith("]"))
            throw new IOException("Unexpected CBaSE fitted model. Expected model " + expectedModel + " or Gamma fallback");
        int n = model == 6 ? 5 : model == 4 ? 4 : 2;
        Path path = required(work, "param_estimates_" + model + ".txt");
        List<String> lines = Files.readAllLines(path);
        if (lines.size() != 1) throw new IOException("Expected one CBaSE parameter estimate");
        String[] estimates = lines.get(0).split(",\\s*", -1);
        String[] values = raw.substring(1,raw.length()-1).split(",\\s*", -1);
        if (estimates.length != n+2 || values.length != n || !Integer.toString(model).equals(estimates[n+1]))
            throw new IOException("Inconsistent CBaSE model or number of parameters");
        var params = new ArrayList<Double>();
        for (int i = 0; i < n; i++) {
            String value = values[i];
            if (value.startsWith("np.float64(") && value.endsWith(")")) value = value.substring(11,value.length()-1);
            double actual = number(value);
            double rounded = number(estimates[i]);
            double bound = n > 2 && i == n-1 ? 0.9999 : 100.0;
            if (actual < 1e-5 || actual > bound || Math.abs(actual-rounded) > halfStep(rounded))
                throw new IOException("Invalid or inconsistent CBaSE parameter " + (i+1));
            params.add(actual);
        }
        // The script retains 1e20 when every fit fails its objective check.
        double objective = number(estimates[n]);
        if (objective <= 0 || objective >= 1e20)
            throw new IOException("CBaSE reported no converging parameter estimate");
        return new Fit(model,List.copyOf(params),objective,path);
    }

    private static Map<String,int[]> observed(Path file) throws IOException {
        var counts = new HashMap<String,int[]>();
        try (var in = Files.newBufferedReader(file)) {
            if (!"Gene\tmut_eff\tmut_nuc\tcontext".equals(in.readLine()))
                throw new IOException("Unexpected CBaSE cohort header");
            for (String line; (line = in.readLine()) != null;) {
                String[] row = fields(line,4,"cohort");
                int i = switch (row[1]) {
                    case "missense" -> 0;
                    case "nonsense" -> 1;
                    case "coding-synon" -> 2;
                    default -> -1;
                };
                if (i >= 0) counts.computeIfAbsent(row[0], k -> new int[3])[i]++;
            }
        }
        return counts;
    }

    private static Map<String,int[]> preparation(Path file, Map<String,int[]> input) throws IOException {
        var counts = new HashMap<String,int[]>();
        int[] zero = new int[3];
        try (var in = Files.newBufferedReader(file)) {
            for (String line; (line = in.readLine()) != null;) {
                String[] row = fields(line,8,"data preparation");
                for (int i = 1; i <= 3; i++) {
                    if (number(row[i]) < 0) throw new IOException("Negative CBaSE expectation for " + row[0]);
                }
                int length = count(row[7]);
                if (length == 0 || length % 3 != 0)
                    throw new IOException("Invalid CBaSE coding length for " + row[0]);
                int[] values = input.getOrDefault(row[0],zero);
                checkCounts(row,4,values);
                if (counts.putIfAbsent(row[0],values) != null)
                    throw new IOException("Duplicate CBaSE gene in data preparation " + row[0]);
            }
        }
        return counts;
    }

    private static String[] fields(String line, int n, String source) throws IOException {
        String[] row = line.split("\t",-1);
        if (row.length != n || row[0].isBlank() || !row[0].equals(row[0].strip()))
            throw new IOException("Malformed CBaSE " + source);
        return row;
    }

    private static void checkCounts(String[] row, int offset, int[] expected) throws IOException {
        for (int i = 0; i < 3; i++)
            if (count(row[offset+i]) != expected[i])
                throw new IOException("Inconsistent CBaSE observed counts for " + row[0]);
    }

    private static int count(String raw) throws IOException {
        try {
            int n = Integer.parseInt(raw);
            if (n >= 0) return n;
        } catch (NumberFormatException ignored) {
            // Handle overflow and malformed integers identically.
        }
        throw new IOException("Invalid CBaSE count or length " + raw);
    }

    private static double number(String raw) throws IOException {
        if (NUMBER.matcher(raw).matches()) {
            double x = Double.parseDouble(raw);
            if (Double.isFinite(x)) return x;
        }
        throw new IOException("Invalid CBaSE numeric value " + raw);
    }

    private static double probability(String raw) throws IOException {
        double x = number(raw);
        if (x < 0 || x > 1) throw new IOException("CBaSE probability out of range " + raw);
        return x;
    }

    // Python %e prints six digits after the decimal. Do not use a fixed epsilon for tiny tail values.
    private static double halfStep(double x) {
        if (x == 0) return 0;
        return 0.5 * Math.pow(10, Math.floor(Math.log10(Math.abs(x)))-6) + 8*Math.ulp(x);
    }

    private static void verifyBh(List<Row> rows) throws IOException {
        rows.sort(Comparator.comparingDouble(Row::p));
        double lower = 1, upper = 1;
        for (int i = rows.size()-1; i >= 0; i--) {
            Row r = rows.get(i);
            double rank = (i+1.0)/rows.size();
            double radius = halfStep(r.p);
            lower = Math.min(lower,(r.p-radius)/rank);
            upper = Math.min(upper,(r.p+radius)/rank);
            double delta = halfStep(r.q);
            if (r.q+delta < lower || r.q-delta > upper)
                throw new IOException("CBaSE q_pos disagrees with Benjamini-Hochberg correction for " + r.gene);
        }
    }
}
