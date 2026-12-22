/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.EnumMap;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import jdistlib.ChiSquare;
import jdistlib.T;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.QRDecomposition;
import org.jlinalg.regression.FirthLogistic;

/** Phenome-wide tests of the four CNV dosage mechanisms in P211, Table 1. */
final class CopyNumberModels {
    static final String HELP = """
            logistf cnv --input design.tsv[.gz] --out NEW [--copy-number cn]
              [--binary disease,trait] [--quantitative height,mass] [--trait-count N]
              [--binary-covariates age,sex,array,pc1] [--quantitative-covariates age,sex]
              Name at least one outcome. Use high-confidence copy numbers 1, 2 or 3 and binary 0/1.
              Mark excluded calls and missing values NA or blank. Supply preprocessed numeric traits.
              M uses -1/0/1, U uses 1/0/1, DEL excludes duplications, DUP excludes deletions.
              Fit Firth models with profile limits for binary traits and OLS for quantitative traits.
            logistf cnv-summary --input estimates.tsv[.gz] --out NEW [--trait-count N]
              Supply a tab-separated header trait,family,model,estimate,std_error,lower95,upper95,p_value.
              Provide M, U, DEL and DUP once per trait. Use family binary or quantitative.
              Both commands write models.tsv and selected.tsv. Default denominator is the number of
              traits supplied. Use --trait-count for the full study when running a subset.
              Check both Bonferroni thresholds and tied_models before interpreting a minimum P.
            """;
    private static final String[] COLUMNS = {
        "trait", "family", "model", "estimate", "std_error", "lower95", "upper95", "p_value"
    };
    private static final Set<String> FIT = Set.of("input", "out", "trait-count", "binary", "quantitative",
            "binary-covariates", "quantitative-covariates", "copy-number");
    private static final Set<String> SUMMARY = Set.of("input", "out", "trait-count");

    private CopyNumberModels() { }

    private enum Dosage {
        M(-1, 0, 1), U(1, 0, 1), DEL(1, 0, Double.NaN), DUP(Double.NaN, 0, 1);
        final double[] codes;
        Dosage(double... codes) { this.codes = codes; }
        double encode(double copies) {
            return Double.isNaN(copies) ? Double.NaN : codes[(int) copies - 1];
        }
    }

    private record Estimate(String trait, String family, Dosage model, double beta, double se,
                            double low, double high, double p, double logP, int n, int cases) {
        Estimate {
            if (trait.isBlank() || !(family.equals("binary") || family.equals("quantitative"))
                    || !Double.isFinite(beta) || !Double.isFinite(se) || se <= 0
                    || !Double.isFinite(low) || !Double.isFinite(high) || low > beta || beta > high
                    || !(p >= 0 && p <= 1) || !(logP <= 0)) {
                throw new IllegalArgumentException("Check trait, family, finite effects, intervals, SE and P values");
            }
        }

        Object[] fields() {
            return new Object[]{trait, family, model, beta, se, low, high, p, n < 0 ? "NA" : n,
                    cases < 0 ? "NA" : cases, Double.isFinite(logP) ? logP : "NA"};
        }
    }

    static int run(String method, String[] args, PrintStream out, PrintStream err) {
        boolean summary = method.equals("cnv-summary");
        var options = FollowupSupport.options(args, summary ? SUMMARY : FIT);
        return VariantScoreAnalysis.execute("logistf", method, options, out, err, (dir, manifest, warnings) -> {
            Path file = Path.of(FollowupSupport.required(options, "input"));
            var groups = new LinkedHashMap<String, EnumMap<Dosage, Estimate>>();
            try (var reader = FollowupSupport.textReader(file)) {
                String first = reader.readLine();
                if (first == null) throw new IOException("Supply a tab-separated header and data");
                var header = new LinkedHashMap<String, Integer>();
                for (String name : first.split("\t", -1)) {
                    if (name.isBlank() || header.putIfAbsent(name, header.size()) != null) {
                        throw new IOException("Check blank or duplicated columns");
                    }
                }
                if (summary) {
                    if (!header.keySet().containsAll(List.of(COLUMNS))) {
                        throw new IOException("Required fields are " + String.join(", ", COLUMNS));
                    }
                    String line;
                    int number = 1;
                    while ((line = reader.readLine()) != null) {
                        String[] cells = split(line, header.size(), ++number);
                        String[] v = Arrays.stream(COLUMNS).map(k -> cells[header.get(k)]).toArray(String[]::new);
                        Dosage model;
                        try {
                            model = Dosage.valueOf(v[2]);
                        } catch (IllegalArgumentException e) {
                            throw new IOException("Expected M, U, DEL or DUP on line " + number);
                        }
                        double p = number(v[7], number);
                        var result = new Estimate(v[0], v[1], model, number(v[3], number), number(v[4], number),
                                number(v[5], number), number(v[6], number), p, Math.log(p), -1, -1);
                        var group = groups.computeIfAbsent(v[0], k -> new EnumMap<>(Dosage.class));
                        if (group.putIfAbsent(model, result) != null) {
                            throw new IOException("Repeated dosage model on line " + number);
                        }
                    }
                    manifest.put("source", "Supplied estimates and probabilities. No participant refit.");
                } else {
                    fit(options, reader, header, groups, manifest, warnings);
                }
            }
            if (groups.isEmpty()) throw new IOException("Supply at least one trait");
            int count = FollowupSupport.integer(options, "trait-count", groups.size(), groups.size(), Integer.MAX_VALUE);
            if (count < groups.size()) throw new IOException("--trait-count must cover all supplied traits");
            write(dir, groups, count, manifest, warnings);
        });
    }

    private static void write(Path dir, Map<String, EnumMap<Dosage, Estimate>> groups, int count,
                              Map<String, Object> manifest, List<String> warnings) throws IOException {
        var names = new ArrayList<>(List.of(COLUMNS));
        names.addAll(List.of("n", "cases", "log_p_value"));
        var winners = new ArrayList<>(names);
        winners.addAll(List.of("significant", "strict_significant", "tied_models"));
        double cutoff = 0.05 / count;
        double strict = 0.05 / (4.0 * count);
        int primary = 0;
        int sensitivity = 0;
        int ties = 0;
        int zeros = 0;
        try (var all = VariantScoreAnalysis.output(dir, "models.tsv", names.toArray(String[]::new));
             var selected = VariantScoreAnalysis.output(dir, "selected.tsv", winners.toArray(String[]::new))) {
            for (var group : groups.values()) {
                if (group.size() != 4 || group.values().stream().map(Estimate::family).distinct().count() != 1) {
                    throw new IOException("Supply all four models with the same family for each trait");
                }
                Estimate best = null;
                var tied = new ArrayList<String>();
                for (Estimate row : group.values()) {
                    all.printRecord(row.fields());
                    if (row.p == 0 && row.n < 0) zeros++;
                    if (best == null || compare(row, best) < 0) {
                        best = row;
                        tied.clear();
                    }
                    if (compare(row, best) == 0) tied.add(row.model.name());
                }
                if (tied.size() > 1) ties++;
                if (best.p <= cutoff) primary++;
                if (best.p <= strict) sensitivity++;
                var fields = new ArrayList<>(Arrays.asList(best.fields()));
                fields.add(best.p <= cutoff);
                fields.add(best.p <= strict);
                fields.add(String.join(",", tied));
                selected.printRecord(fields.toArray());
            }
        }
        if (ties != 0) warnings.add("Tied minimum P in " + ties
                + " traits. Review tied_models. First in M,U,DEL,DUP order shown. No unique winner.");
        if (zeros != 0) warnings.add("Supplied P is zero in " + zeros
                + " models. Recover higher precision for ranking. Unknown log P is NA.");
        manifest.put("traits", groups.size());
        manifest.put("trait_count", count);
        manifest.put("primary_threshold", cutoff);
        manifest.put("strict_threshold", strict);
        manifest.put("primary_count", primary);
        manifest.put("strict_count", sensitivity);
        manifest.put("selection", "Minimum P among M, U, DEL, DUP. Both Bonferroni thresholds are inclusive.");
    }

    private static int compare(Estimate a, Estimate b) {
        // Only use log tails to distinguish computed probabilities lost to underflow.
        if (a.p == 0 && b.p == 0) return Double.compare(a.logP, b.logP);
        return Double.compare(a.p, b.p);
    }

    private static String[] split(String line, int size, int number) throws IOException {
        String[] cells = line.split("\t", -1);
        if (cells.length != size) throw new IOException("Wrong number of fields on line " + number);
        return cells;
    }

    private static double number(String value, int line) throws IOException {
        try {
            double x = Double.parseDouble(value);
            if (Double.isFinite(x)) return x == 0 ? 0 : x;
        } catch (NumberFormatException ignored) {
            // Keep participant values out of diagnostics.
        }
        throw new IOException("Expected a finite numeric value on line " + line);
    }

    private static List<String> columns(Map<String, String> options, String key) {
        if (!options.containsKey(key)) return List.of();
        var result = new LinkedHashSet<String>();
        for (String token : options.get(key).split(",", -1)) {
            String name = token.strip();
            if (name.isBlank() || !result.add(name)) {
                throw new IllegalArgumentException("Check repeated or blank names in --" + key);
            }
        }
        return List.copyOf(result);
    }

    private static void fit(Map<String, String> options, java.io.BufferedReader reader, Map<String, Integer> header,
                            Map<String, EnumMap<Dosage, Estimate>> groups, Map<String, Object> manifest,
                            List<String> warnings) throws IOException {
        String cn = options.getOrDefault("copy-number", "cn");
        var binary = columns(options, "binary");
        var quantitative = columns(options, "quantitative");
        var binaryCov = columns(options, "binary-covariates");
        var quantitativeCov = columns(options, "quantitative-covariates");
        var traits = new LinkedHashSet<>(binary);
        traits.addAll(quantitative);
        var predictors = new LinkedHashSet<>(binaryCov);
        predictors.addAll(quantitativeCov);
        if (traits.isEmpty() || !Collections.disjoint(binary, quantitative)
                || !Collections.disjoint(traits, predictors) || traits.contains(cn) || predictors.contains(cn)
                || (binary.isEmpty() && !binaryCov.isEmpty()) || (quantitative.isEmpty() && !quantitativeCov.isEmpty())) {
            throw new IOException("Name distinct outcomes and separate the CNV and covariates from outcomes");
        }
        var names = new ArrayList<>(List.of(cn));
        names.addAll(traits);
        names.addAll(predictors);
        int[] indexes = new int[names.size()];
        for (int j = 0; j < indexes.length; j++) {
            String name = names.get(j);
            if (!header.containsKey(name)) throw new IOException("Missing column " + name);
            indexes[j] = header.get(name);
        }
        var rows = new ArrayList<double[]>();
        String line;
        int unknown = 0;
        while ((line = reader.readLine()) != null) {
            int index = rows.size() + 2;
            String[] cells = split(line, header.size(), index);
            double[] row = new double[indexes.length];
            for (int j = 0; j < row.length; j++) {
                String raw = cells[indexes[j]];
                if (raw.isEmpty() || raw.equals("NA")) {
                    row[j] = Double.NaN;
                    continue;
                }
                double v = number(raw, index);
                if (j == 0 && v != 1 && v != 2 && v != 3) {
                    throw new IOException("Use 1, 2, 3 or NA for copy number on line " + index);
                }
                if (j > 0 && j <= binary.size() && v != 0 && v != 1) {
                    throw new IOException("Use 0, 1 or NA for binary traits on line " + index);
                }
                row[j] = v;
            }
            if (Double.isNaN(row[0])) unknown++;
            rows.add(row);
        }
        int missing = 0;
        for (String trait : traits) {
            boolean isBinary = binary.contains(trait);
            var cov = isBinary ? binaryCov : quantitativeCov;
            int[] adjust = cov.stream().mapToInt(names::indexOf).toArray();
            int outcome = names.indexOf(trait);
            var eligible = new ArrayList<double[]>();
            for (double[] row : rows) {
                if (Double.isNaN(row[0]) || Double.isNaN(row[outcome])) continue;
                boolean complete = true;
                for (int j : adjust) if (Double.isNaN(row[j])) complete = false;
                if (complete) eligible.add(row);
            }
            missing += rows.size() - unknown - eligible.size();
            var group = new EnumMap<Dosage, Estimate>(Dosage.class);
            for (Dosage model : Dosage.values()) {
                try {
                    group.put(model, estimate(eligible, trait, outcome, isBinary, cov, adjust, model));
                } catch (RuntimeException e) {
                    throw new IOException("Cannot compare all four models for " + trait + " (" + model + "). "
                            + e.getMessage(), e);
                }
            }
            groups.put(trait, group);
        }
        if (unknown > 0 || missing > 0) {
            warnings.add("Excluded " + unknown + " rows with missing CN and " + missing
                    + " additional trait-observation pairs with missing outcome or covariates. Review n in models.tsv.");
        }
        manifest.put("input_rows", rows.size());
        manifest.put("missing_copy_number", unknown);
        manifest.put("missing_trait_observations", missing);
        manifest.put("binary_method", "Firth profile likelihood, leverage-augmented SE and 95% profile limits");
        manifest.put("quantitative_method", "OLS with two-sided Student t test and estimate +/- 1.96 SE");
    }

    private static Estimate estimate(List<double[]> rows, String trait, int outcome, boolean binary,
                                     List<String> cov, int[] adjust, Dosage model) {
        int n = 0;
        for (double[] row : rows) if (!Double.isNaN(model.encode(row[0]))) n++;
        int p = 2 + cov.size();
        if (n <= p) throw new IllegalArgumentException("Insufficient complete observations");
        double[][] x = new double[n][p];
        double[] y = new double[n];
        int i = 0;
        for (double[] row : rows) {
            double dosage = model.encode(row[0]);
            if (Double.isNaN(dosage)) continue;
            y[i] = row[outcome];
            x[i][0] = 1;
            x[i][1] = dosage;
            for (int j = 0; j < adjust.length; j++) x[i][j + 2] = row[adjust[j]];
            i++;
        }
        if (!binary) {
            var fit = LogistfSelection.linear(y, x);
            double beta = fit.beta()[1];
            double se = fit.se()[1];
            double logP = Math.min(0, Math.log(2) + T.cumulative(-Math.abs(beta / se), n - p, true, true));
            return new Estimate(trait, "quantitative", model, beta, se, beta - 1.96*se, beta + 1.96*se,
                    Math.exp(logP), logP, n, -1);
        }
        var terms = new ArrayList<>(List.of("(Intercept)", "dosage"));
        terms.addAll(cov);
        var design = new LogistfCli.Design(terms, x, y, new double[n], 1, 0);
        var test = LogistfCli.test(design, 0);
        double cutoff = ChiSquare.quantile(0.95, 1, true, false);
        double low = LogistfCli.endpoint(design, test, cutoff, -1);
        double high = LogistfCli.endpoint(design, test, cutoff, 1);
        double se = augmentedError(x, test.full());
        return new Estimate(trait, "binary", model, test.beta(), se, low, high, test.pValue(),
                test.logPValue(), n, (int) Arrays.stream(y).sum());
    }

    // logistf 1.26.0 uses the augmented information X' diag(w_i (1+h_i)) X.
    // Profile limits above use the same-design likelihood, independently of the reported SE.
    private static double augmentedError(double[][] x, FirthLogistic.Fit fit) {
        double[] beta = fit.coefficients();
        double[] inverse = fit.covariance();
        int p = beta.length;
        for (double[] row : x) {
            double eta = 0;
            for (int j = 0; j < p; j++) eta = Math.fma(beta[j], row[j], eta);
            double e = Math.exp(-Math.abs(eta));
            double w = e / ((1+e) * (1+e));
            double h = 0;
            for (int j = 0; j < p; j++) {
                for (int k = 0; k < p; k++) h += w * row[j] * inverse[j*p+k] * row[k];
            }
            if (!Double.isFinite(h) || h < -1e-7 || h > 1+1e-7) {
                throw new ArithmeticException("Check rank and scaling of the binary design");
            }
            double scale = Math.sqrt(w * (1 + Math.min(1, Math.max(0, h))));
            for (int j = 0; j < p; j++) row[j] *= scale;
        }
        var r = new QRDecomposition(new Array2DRowRealMatrix(x, false)).getR();
        double[] v = new double[p];
        double norm = 0;
        for (int j = 1; j < p; j++) {
            double value = j == 1 ? 1 : 0;
            for (int k = 1; k < j; k++) value -= r.getEntry(k, j) * v[k];
            v[j] = value / r.getEntry(j, j);
            norm = Math.hypot(norm, v[j]);
        }
        return norm;
    }
}
