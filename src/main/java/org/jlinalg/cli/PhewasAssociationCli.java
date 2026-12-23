/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;

import org.jlinalg.compute.BackendContext;
import org.jlinalg.compute.BackendPolicy;
import org.jlinalg.multipletesting.WeightedBenjaminiHochberg;
import org.jlinalg.cli.PhewasAssociation.Test;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;

/** Batch PheWAS for explicitly typed outcomes and numeric predictors. */
final class PhewasAssociationCli {
    private PhewasAssociationCli() {}
    private static final Set<String> OPTIONS = Set.of("input", "predictors", "covariates", "binary",
            "quantitative", "deep", "coding", "min-records", "alpha", "out");
    private static final String HELP = """
            phewas associate --input cohort.tsv --predictors prs1,prs2 --coding score
                --binary diabetes,cad --quantitative bmi --covariates age,sex,pc1 --out NEW
            phewas associate --input cohort.tsv --predictors rs1 --coding genotype
                --deep assigned/phenotypes.tsv --covariates age,sex --out NEW
            Supply a unique eid column. Use numeric covariates, 0/1 binary outcomes, and NA for missing data.
            Choose score for numeric predictors or genotype for 0/1/2 hard calls. Files may be gzipped.
            Use --deep instead of named outcomes for grouped phewas deep classifications.
            --min-records 20 applies per model and per binary group. --alpha 0.05 applies across fitted tests.
            Read WARNINGS.md and models.tsv before using associations.tsv. See docs/literature/phewas-association.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.equals(args, new String[]{"--help"})) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("PheWAS", "associate", opts, out, err,
                    (dir, manifest, warnings) -> analyze(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See phewas associate --help.");
            return 2;
        }
    }

    private static List<String> names(Map<String,String> opts, String key, Set<String> selected) {
        if (!opts.containsKey(key)) return List.of();
        var columns = List.of(required(opts, key).split(",", -1));
        for (String s : columns) if (s.isBlank() || !s.equals(s.strip()) || s.equals("eid") || !selected.add(s))
            throw new IllegalArgumentException("Use distinct column names across all roles and reserve eid for IDs");
        return columns;
    }

    private record Cohort(Map<String,Integer> ids, Map<String,double[]> columns) { }

    private static Cohort cohort(Path path, Set<String> selected, Set<String> binary,
                                 Set<String> genotypes) throws IOException {
        var ids = new HashMap<String,Integer>();
        var columns = new LinkedHashMap<String,double[]>();
        for (String s : selected) columns.put(s, new double[1024]);
        int n = 0;
        try (var table = open(path, "eid")) {
            if (!table.getHeaderNames().containsAll(selected))
                throw new IOException("Check named predictor, covariate and outcome columns in --input");
            for (var row : table) {
                String id = field(row, "eid");
                if (id.equals("NA") || ids.putIfAbsent(id, n) != null)
                    throw new IOException("Use one row per nonmissing eid in --input");
                for (var entry : columns.entrySet()) {
                    String key = entry.getKey();
                    double[] values = entry.getValue();
                    if (values.length == n) {
                        values = Arrays.copyOf(values, Math.multiplyExact(2, n));
                        entry.setValue(values);
                    }
                    String s = row.get(key);
                    if (s.equals("NA")) values[n] = Double.NaN;
                    else {
                        double v;
                        try { v = number(s, key); }
                        catch (IOException ex) {
                            throw new IOException("Use finite numbers or NA in " + key + " at row " + row.getRecordNumber());
                        }
                        if (binary.contains(key) && v != 0 && v != 1)
                            throw new IOException("Expected 0, 1 or NA for outcome " + key);
                        if (genotypes.contains(key) && v != 0 && v != 1 && v != 2)
                            throw new IOException("Expected 0, 1, 2 or NA for hard calls in " + key);
                        values[n] = v;
                    }
                }
                n++;
            }
        }
        if (ids.isEmpty()) throw new IOException("Supply a nonempty --input");
        columns.replaceAll((key, v) -> Arrays.copyOf(v, ids.size()));
        return new Cohort(ids, columns);
    }

    @FunctionalInterface
    private interface Scan { void run(String phenotype, double[] values, boolean binary); }

    private static void scanDeep(Path path, Map<String,Integer> ids, Scan scan) throws IOException {
        // One outcome in memory. Each target must contain the full roster exactly once.
        Set<String> seen = new HashSet<>();
        BitSet assigned = new BitSet(ids.size());
        double[] values = new double[ids.size()];
        String target = null;
        try (var table = open(path, "eid", "phecode", "classification")) {
            for (var row : table) {
                String code = field(row, "phecode");
                if (!code.equals(target)) {
                    if (!seen.add(code)) throw new IOException("Group --deep rows by phecode");
                    if (target != null) {
                        if (assigned.cardinality() != ids.size()) throw new IOException("Incomplete --deep roster for " + target);
                        scan.run(target, values, true);
                        assigned.clear();
                    }
                    target = code;
                }
                Integer i = ids.get(field(row, "eid"));
                if (i == null || assigned.get(i)) throw new IOException("Unknown or repeated eid in --deep for " + code);
                assigned.set(i);
                values[i] = switch (field(row, "classification")) {
                    case "case" -> 1;
                    case "control" -> 0;
                    case "excluded", "below_threshold" -> Double.NaN;
                    default -> throw new IOException("Check --deep classification for " + code);
                };
            }
        }
        if (target == null || assigned.cardinality() != ids.size())
            throw new IOException("Supply a complete roster for every --deep target");
        scan.run(target, values, true);
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        var selected = new LinkedHashSet<String>();
        var predictors = names(opts, "predictors", selected);
        var covariates = names(opts, "covariates", selected);
        var binary = names(opts, "binary", selected);
        var linear = names(opts, "quantitative", selected);
        if (predictors.isEmpty()) throw new IOException("Supply --predictors");
        if (opts.containsKey("deep") == (!binary.isEmpty() || !linear.isEmpty()))
            throw new IOException("Supply --binary and/or --quantitative, or use --deep alone for outcomes");
        boolean genotype = switch (required(opts, "coding")) {
            case "genotype" -> true;
            case "score" -> false;
            default -> throw new IOException("Choose --coding genotype or score");
        };
        int minimum = FollowupSupport.integer(opts, "min-records", 20, 1, Integer.MAX_VALUE);
        double alpha = FollowupSupport.number(opts, "alpha", 0.05);
        if (!(alpha > 0 && alpha < 1)) throw new IOException("Choose --alpha between 0 and 1");
        Pin input = input(opts, "input");
        Pin deep = opts.containsKey("deep") ? input(opts, "deep") : null;
        var hashes = new LinkedHashMap<String,String>();
        hashes.put("input", input.sha256());
        if (deep != null) hashes.put("deep", deep.sha256());
        manifest.put("input_sha256", hashes);
        manifest.put("min_records", minimum);
        manifest.put("alpha", alpha);
        var data = cohort(input.path(), selected, Set.copyOf(binary), genotype ? Set.copyOf(predictors) : Set.of());
        double[][] cov = covariates.stream().map(data.columns::get).toArray(double[][]::new);
        var tests = new LinkedHashMap<String,List<Test>>();
        for (String s : predictors) tests.put(s, new ArrayList<>());
        try (var context = BackendContext.select(BackendPolicy.CPU)) {
            Scan scan = (name, y, isBinary) -> {
                for (String s : predictors)
                    tests.get(s).add(PhewasAssociation.test(name, s, y, data.columns.get(s), cov,
                            isBinary, genotype, minimum, context.backend()));
            };
            if (deep != null) scanDeep(deep.path(), data.ids, scan);
            else {
                for (String s : binary) scan.run(s, data.columns.get(s), true);
                for (String s : linear) scan.run(s, data.columns.get(s), false);
            }
        }
        input.check();
        if (deep != null) deep.check();
        manifest.put("participants", data.ids.size());
        if (genotype) warnings.add("WARNING. HWE_p reproduces the PheWAS 0.99.6 lower tail. "
                + "Use HWE_upper for the ordinary upper-tail test. Both use all complete participants.");
        write(dir, tests.values().stream().flatMap(List::stream).toList(), alpha, manifest, warnings);
    }

    private static void write(Path dir, List<Test> tests, double alpha, Map<String,Object> manifest,
                              List<String> warnings) throws IOException {
        var skipped = new TreeMap<String,Integer>();
        for (Test t : tests) if (t.estimate() == null) skipped.merge(t.note(), 1, Integer::sum);
        double[] p = tests.stream().filter(t -> t.estimate() != null).mapToDouble(t -> t.estimate().p()).toArray();
        manifest.put("requested_models", tests.size());
        manifest.put("successful_tests", p.length);
        manifest.put("omitted_models", skipped);
        if (p.length == 0) throw new IOException("No reportable models " + skipped
                + ". Check variation, complete cases, design rank and --min-records");
        if (p.length < tests.size()) warnings.add("WARNING. Omitted " + (tests.size() - p.length)
                + " models " + skipped + ". See models.tsv. Check completeness, variation, coding, "
                + "separation and design rank. Multiplicity uses " + p.length + " fitted tests only.");
        double[] q = WeightedBenjaminiHochberg.adjust(p);
        String[] header = {"phenotype", "snp", "beta", "SE", "OR", "p", "type", "n_total", "n_cases",
                "n_controls", "HWE_p", "allele_freq", "n_no_snp", "note", "p.value", "bonferroni", "fdr", "q", "HWE_upper"};
        try (var all = VariantScoreAnalysis.output(dir, "models.tsv", header);
             var ok = VariantScoreAnalysis.output(dir, "associations.tsv", header)) {
            int i = 0;
            for (Test t : tests) {
                var e = t.estimate();
                boolean untyped = t.note().equals("insufficient_complete_records")
                        || t.note().equals("nonvarying_outcome_or_predictor");
                boolean counts = t.binary() && !untyped;
                Object[] row = {t.phenotype(), t.predictor(), e == null ? "NA" : e.beta(),
                        e == null ? "NA" : e.se(), e == null ? "NA" : value(e.odds()), e == null ? "NA" : e.p(),
                        untyped ? "NA" : t.binary() ? "logistic" : "linear", t.total(),
                        counts ? t.cases() : "NA", counts ? t.total() - t.cases() : "NA",
                        value(t.hwe()), value(t.frequency()), t.missingPredictor(), t.note(),
                        e == null ? "NA" : flag(e.p() <= alpha),
                        e == null ? "NA" : flag(e.p() <= alpha / p.length),
                        e == null ? "NA" : flag(q[i] <= alpha), e == null ? "NA" : q[i], value(t.hweUpper())};
                all.printRecord(row);
                if (e != null) { ok.printRecord(row); i++; }
            }
        }
    }

    private static Object value(double x) { return Double.isNaN(x) ? "NA" : x; }
    private static String flag(boolean b) { return b ? "TRUE" : "FALSE"; }
}
