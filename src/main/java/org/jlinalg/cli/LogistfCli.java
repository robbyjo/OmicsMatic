/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import jdistlib.ChiSquare;
import org.apache.commons.math3.analysis.UnivariateFunction;
import org.apache.commons.math3.analysis.solvers.BrentSolver;
import org.jlinalg.regression.FirthLogistic;

final class LogistfCli {
    private static final String INTERCEPT = "(Intercept)";
    private static final Set<String> OPTIONS = Set.of("input", "out", "response", "offset",
            "predictors", "test", "null", "confidence");
    static final String HELP = """
            logistf fit --input design.tsv[.gz] --out NEW [--response outcome] [--predictors x1,x2]
              [--offset COLUMN] [--test TERM] [--null 0] [--confidence 0.95]
              Fit Firth logistic regression to independent binary observations. Supply a full-rank numeric design.
              The response is 0 or 1. Include both classes. Every selected value must be finite and present.
              The intercept is added automatically. By default all columns except response and offset are predictors.
              Use --predictors to select numeric columns when your table includes identifiers or other metadata.
              Encode factors and interactions as design columns. An offset has a fixed coefficient of one.
              The last model term is tested by default. Supply --test '(Intercept)' to test the intercept.
              coefficients.tsv gives inverse-information standard errors. test.tsv gives a same-design
              penalized likelihood-ratio test. --confidence also writes a profile interval for the tested term.
            """;

    private LogistfCli() { }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("fit-original")) {
            return LogistfOriginal.run(Arrays.copyOfRange(args, 1, args.length), out, err);
        }
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")
                || Arrays.asList(args).contains("-h")) {
            out.print(HELP);
            out.print(LogistfSelection.HELP);
            out.print(CopyNumberModels.HELP);
            out.print(LogistfOriginal.HELP);
            return 0;
        }
        try {
            if (args[0].equals("cnv") || args[0].equals("cnv-summary")) {
                return CopyNumberModels.run(args[0], Arrays.copyOfRange(args, 1, args.length), out, err);
            }
            if (args[0].equals("select")) {
                return LogistfSelection.run(Arrays.copyOfRange(args, 1, args.length), out, err);
            }
            if (!args[0].equals("fit")) throw new IllegalArgumentException("Unknown logistf operation " + args[0]);
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            return VariantScoreAnalysis.execute("logistf", "fit", options, out, err,
                    (dir, manifest, warnings) -> fit(options, dir, manifest));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See logistf --help.");
            return 2;
        }
    }

    record Design(List<String> terms, double[][] x, double[] y, double[] offset, int tested, double nullValue) { }

    static Design read(Map<String, String> options) throws IOException {
        return read(options, true);
    }

    static Design read(Map<String, String> options, boolean binary) throws IOException {
        Path input = Path.of(FollowupSupport.required(options, "input"));
        String response = options.getOrDefault("response", "outcome");
        String offset = options.get("offset");
        if (response.equals(offset)) throw new IOException("Use distinct response and offset columns");
        var predictors = new LinkedHashSet<String>();
        var rows = new ArrayList<double[]>();
        var outcomes = new ArrayList<Double>();
        var offsets = new ArrayList<Double>();
        try (var reader = FollowupSupport.textReader(input)) {
            String line = reader.readLine();
            if (line == null) throw new IOException("Supply a tab-separated header and observations");
            String[] header = line.split("\t", -1);
            var columns = new LinkedHashMap<String, Integer>();
            for (int i = 0; i < header.length; i++) {
                String name = header[i];
                if (name.isBlank() || INTERCEPT.equals(name) || columns.putIfAbsent(name, i) != null) {
                    throw new IOException("Blank, duplicate or reserved column name: " + name);
                }
            }
            int responseIndex = column(columns, response);
            int offsetIndex = offset == null ? -1 : column(columns, offset);
            if (options.containsKey("predictors")) {
                for (String item : options.get("predictors").split(",", -1)) {
                    String name = item.strip();
                    if (name.isEmpty() || name.equals(response) || name.equals(offset) || !predictors.add(name)) {
                        throw new IOException("Duplicate, blank, response or offset in --predictors: " + name);
                    }
                }
            } else {
                predictors.addAll(columns.keySet());
                predictors.remove(response);
                predictors.remove(offset);
            }
            int[] indexes = new int[predictors.size()];
            int count = 0;
            for (String term : predictors) indexes[count++] = column(columns, term);
            while ((line = reader.readLine()) != null) {
                int number = rows.size() + 2;
                String[] cells = line.split("\t", -1);
                if (cells.length != header.length) throw new IOException("Wrong number of fields on line " + number);
                double y = numeric(cells, header, responseIndex, number);
                if (binary && y != 0 && y != 1) throw new IOException("Expected a binary 0 or 1 in " + response + " on line " + number);
                double[] x = new double[indexes.length + 1];
                x[0] = 1;
                for (int i = 0; i < indexes.length; i++) x[i + 1] = numeric(cells, header, indexes[i], number);
                rows.add(x);
                outcomes.add(y);
                offsets.add(offsetIndex < 0 ? 0 : numeric(cells, header, offsetIndex, number));
            }
        }
        if (outcomes.isEmpty()) throw new IOException("Supply at least one observation");
        if (binary && (outcomes.stream().allMatch(v -> v == 0) || outcomes.stream().allMatch(v -> v == 1))) {
            throw new IOException("Include observations of both outcome classes");
        }
        var terms = new ArrayList<String>();
        terms.add(INTERCEPT);
        terms.addAll(predictors);
        String tested = options.getOrDefault("test", terms.get(terms.size() - 1));
        if (!terms.contains(tested)) throw new IOException("--test must name a fitted term: " + tested);
        return new Design(List.copyOf(terms), rows.toArray(double[][]::new),
                outcomes.stream().mapToDouble(Double::doubleValue).toArray(),
                offsets.stream().mapToDouble(Double::doubleValue).toArray(), terms.indexOf(tested),
                FollowupSupport.number(options, "null", 0));
    }

    private static int column(Map<String, Integer> columns, String name) throws IOException {
        Integer index = columns.get(name);
        if (index == null) throw new IOException("Missing input column: " + name);
        return index;
    }

    private static double numeric(String[] cells, String[] header, int index, int line) throws IOException {
        try {
            double number = Double.parseDouble(cells[index]);
            if (Double.isFinite(number)) return number;
        } catch (NumberFormatException ignored) {
            // Report the row and field without exposing the supplied data value.
        }
        throw new IOException("Expected a finite number in " + header[index] + " on line " + line
                + ". Resolve missing values or select only numeric design columns with --predictors");
    }

    static double confidence(Map<String, String> options) {
        double value = FollowupSupport.number(options, "confidence", 0.95);
        if (value <= 0 || value >= 1) throw new IllegalArgumentException("--confidence must be strictly between 0 and 1");
        return value;
    }

    private static void fit(Map<String, String> options, Path dir, Map<String, Object> manifest) throws IOException {
        Design data = read(options);
        double level = confidence(options);
        FirthLogistic.Test test = test(data, data.nullValue());
        String term = data.terms().get(data.tested());
        int p = data.terms().size();
        double[] beta = test.full().coefficients();
        double[] covariance = test.full().covariance();
        try (var table = VariantScoreAnalysis.output(dir, "coefficients.tsv", "term", "estimate", "std_error")) {
            for (int j = 0; j < p; j++) {
                table.printRecord(data.terms().get(j), beta[j], Math.sqrt(covariance[j * p + j]));
            }
        }
        try (var table = VariantScoreAnalysis.output(dir, "test.tsv", "term", "null_value",
                "penalized_loglik_full", "penalized_loglik_constrained", "likelihood_ratio", "p_value", "log_p_value")) {
            table.printRecord(term, data.nullValue(), test.full().penalizedLogLikelihood(),
                    test.constrained().penalizedLogLikelihood(), test.likelihoodRatio(), test.pValue(), test.logPValue());
        }
        if (options.containsKey("confidence")) {
            double cutoff = ChiSquare.quantile(level, 1, true, false);
            if (!Double.isFinite(cutoff) || cutoff <= 0) {
                throw new IllegalArgumentException("The requested confidence limit cannot be represented numerically");
            }
            double lower = endpoint(data, test, cutoff, -1);
            double upper = endpoint(data, test, cutoff, 1);
            try (var table = VariantScoreAnalysis.output(dir, "profile.tsv", "term", "confidence", "lower", "upper")) {
                table.printRecord(term, level, lower, upper);
            }
            manifest.put("profile_confidence", level);
        }
        manifest.put("observations", data.y().length);
        manifest.put("cases", (long) Arrays.stream(data.y()).sum());
        manifest.put("terms", data.terms());
        manifest.put("tested_term", term);
        manifest.put("full_fit_iterations", test.full().iterations());
        manifest.put("constrained_fit_iterations", test.constrained().iterations());
        manifest.put("standard_error_method", "Inverse ordinary Fisher information at the Firth coefficient estimates");
        manifest.put("test_method", "Same-design penalized likelihood ratio, chi-square with one degree of freedom");
    }

    static FirthLogistic.Test test(Design data, double nullValue) {
        var result = FirthLogistic.test(data.y(), data.x(), data.offset(), data.tested(), nullValue,
                FirthLogistic.Options.defaults());
        if (!result.converged()) {
            throw new IllegalArgumentException("Firth fit failed at coefficient value " + nullValue + " ("
                    + result.status() + ", full " + result.full().reason() + ", constrained "
                    + result.constrained().reason() + "). Check predictor scale, rank and the supplied hypothesis");
        }
        return result;
    }

    static double endpoint(Design data, FirthLogistic.Test result, double cutoff, int direction) {
        double estimate = result.beta();
        double step = direction * result.standardError();
        // Search in standard-error units so scaling a design column does not alter root precision.
        UnivariateFunction residual = distance -> distance == 0 ? -cutoff
                : test(data, Math.fma(step, distance, estimate)).likelihoodRatio() - cutoff;
        double left = 0;
        double right = 1;
        for (int attempt = 0; attempt < 40; attempt++) {
            double value = residual.value(right);
            if (value >= 0) {
                double distance = value == 0 ? right : new BrentSolver(1e-11, 1e-10, 0)
                        .solve(100, residual, left, right);
                return Math.fma(step, distance, estimate);
            }
            left = right;
            right *= 2;
        }
        throw new IllegalArgumentException("Could not bracket the " + (direction < 0 ? "lower" : "upper")
                + " profile limit. Review predictor scaling and the requested confidence level");
    }
}
