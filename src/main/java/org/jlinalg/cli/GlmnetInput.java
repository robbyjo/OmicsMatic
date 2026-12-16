/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.io.OutputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.DigestInputStream;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.HexFormat;
import java.util.Locale;
import java.util.Map;
import java.util.zip.GZIPInputStream;

record GlmnetInput(String[] sampleIds, String[] featureNames, double[][] x, double[] y,
                   int[] folds, double[] lambdas, double alpha, String family,
                   boolean standardize, boolean intercept) {
    record Loaded(GlmnetInput data, String sha256) {}

    static Loaded read(Path path, Map<String, String> options, boolean original, boolean stability) throws IOException {
        String family = FollowupSupport.required(options, "family");
        if (!family.equals("gaussian") && !family.equals("binomial"))
            throw new IOException("--family must be gaussian or binomial.");
        double alpha = FollowupSupport.number(options, "alpha", 1.0);
        if (alpha < 0 || alpha > 1) throw new IOException("--alpha must be between 0 and 1.");
        boolean standardize = FollowupSupport.bool(options, "standardize", true);
        boolean intercept = FollowupSupport.bool(options, "intercept", true);
        String grid = options.getOrDefault("lambdas", "auto");
        double[] lambdas = lambdaGrid(grid, original);

        MessageDigest digest;
        try {
            digest = MessageDigest.getInstance("SHA-256");
        } catch (NoSuchAlgorithmException ex) {
            throw new AssertionError(ex);
        }
        var samples = new ArrayList<String>();
        var rows = new ArrayList<double[]>();
        var outcomes = new ArrayList<Double>();
        var foldIds = new ArrayList<Integer>();
        var seen = new HashSet<String>();
        String[] features;
        int responseColumn = stability ? 1 : 2;
        int firstPredictor = responseColumn + 1;
        try (var raw = new DigestInputStream(Files.newInputStream(path), digest);
             InputStream content = path.toString().toLowerCase(Locale.ROOT).endsWith(".gz")
                     ? new GZIPInputStream(raw) : raw;
             var reader = new BufferedReader(new InputStreamReader(content, StandardCharsets.UTF_8.newDecoder()))) {
            String header = reader.readLine();
            String[] fields = header == null ? new String[0] : header.split("\t", -1);
            if (fields.length < firstPredictor + 2 || !fields[0].equals("sample_id")
                    || (!stability && !fields[1].equals("fold")) || !fields[responseColumn].equals("response"))
                throw new IOException("Expected " + (stability ? "sample_id, response" : "sample_id, fold, response")
                        + " and at least two named numeric predictors in a tab-separated header.");
            features = Arrays.copyOfRange(fields, firstPredictor, fields.length);
            var names = new HashSet<String>(Arrays.asList("sample_id", "fold", "response", "(Intercept)"));
            for (String feature : features) {
                if (!validLabel(feature) || !names.add(feature))
                    throw new IOException("Blank, duplicate or reserved predictor name: " + feature);
            }
            String line;
            while ((line = reader.readLine()) != null) {
                int row = rows.size() + 2;
                String[] values = line.split("\t", -1);
                if (values.length != fields.length) throw new IOException("Wrong number of columns on line " + row);
                if (!validLabel(values[0]) || !seen.add(values[0]))
                    throw new IOException("Blank or duplicate sample_id on line " + row);
                if (!stability) {
                    try {
                        int fold = Integer.parseInt(values[1]);
                        if (fold < 1) throw new IOException("Fold IDs must start at one (line " + row + ").");
                        foldIds.add(fold);
                    } catch (NumberFormatException ex) {
                        throw new IOException("Expected an integer fold on line " + row, ex);
                    }
                }
                double outcome = numeric(values[responseColumn], "response", row);
                if (family.equals("binomial") && outcome != 0 && outcome != 1)
                    throw new IOException("Binomial response must be 0 or 1 (line " + row + ").");
                double[] predictors = new double[features.length];
                for (int j = 0; j < features.length; j++) {
                    predictors[j] = numeric(values[j + firstPredictor], features[j], row);
                    if (stability && predictors[j] < 0)
                        throw new IOException("The stability workflow requires nonnegative predictors (line " + row + ").");
                }
                samples.add(values[0]);
                outcomes.add(outcome);
                rows.add(predictors);
            }
            raw.transferTo(OutputStream.nullOutputStream());
        }
        int[] folds = foldIds.stream().mapToInt(Integer::intValue).toArray();
        if (stability) {
            if (rows.size() < 10) throw new IOException("The ten-fold stability workflow requires at least ten samples.");
        } else {
            int nf = Arrays.stream(folds).max().orElse(0);
            if (nf < 3 || nf > folds.length) throw new IOException("Supply at least three nonempty consecutive folds numbered from one.");
            int[] sizes = new int[nf];
            for (int fold : folds) sizes[fold - 1]++;
            for (int size : sizes) if (size == 0) throw new IOException("Fold IDs must be consecutive from one.");
        }
        double[] y = outcomes.stream().mapToDouble(Double::doubleValue).toArray();
        GlmnetInput input = new GlmnetInput(samples.toArray(String[]::new), features, rows.toArray(double[][]::new),
                y, folds, lambdas, alpha, family, standardize, intercept);
        return new Loaded(input, HexFormat.of().formatHex(digest.digest()));
    }

    private static double[] lambdaGrid(String text, boolean original) throws IOException {
        if (text.equals("auto")) {
            if (!original) throw new IOException("Supply --lambdas with a decreasing grid for native fitting, or use fit-original for glmnet's automatic path.");
            return new double[0];
        }
        String[] tokens = text.split(",", -1);
        if (tokens.length < 2) throw new IOException("Supply at least two decreasing lambda values for cross-validation.");
        double[] grid = new double[tokens.length];
        for (int i = 0; i < grid.length; i++) {
            grid[i] = FollowupSupport.finite(tokens[i], "lambda");
            if (grid[i] < 0 || (i > 0 && grid[i] >= grid[i - 1]))
                throw new IOException("Lambda values must be finite, nonnegative and strictly decreasing.");
        }
        return grid;
    }

    private static boolean validLabel(String value) {
        return !value.isBlank() && value.chars().noneMatch(Character::isISOControl);
    }

    private static double numeric(String text, String column, int line) throws IOException {
        try {
            double value = Double.parseDouble(text);
            if (Double.isFinite(value)) return value;
        } catch (NumberFormatException ignored) {
            // Report the column and line for both malformed and non-finite numbers.
        }
        throw new IOException("Expected a finite number in " + column + " on line " + line);
    }
}
