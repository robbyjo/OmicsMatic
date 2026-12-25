/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;

import org.jlinalg.compute.BackendPolicy;
import org.jlinalg.genetics.GenesisRankNormalisation;
import org.jlinalg.genetics.PlinkBedDataset;
import org.jlinalg.ols.Ols;
import org.jlinalg.ols.OlsOptions;
import org.jlinalg.pipeline.OmicsTransforms;

import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Per-trait covariate regression, residual ranking and forward conditional tests. */
final class PlinkQuantitative {
    private PlinkQuantitative() {}

    static final Set<String> ALLOWED = Set.of("task", "engine", "cohort", "model", "covariates",
            "transform", "rank-method", "missing", "bfile", "genome-build", "condition-list",
            "initial-p", "conditional-p", "max-steps", "out", "options-file", "trait-covariates",
            "adjust", "associations", "total-tests");
    static final String HELP = """
        plink-tools --task quantitative --engine native --model no-snp|prepare|scan|stepwise|scan-all|stepwise-all
          --cohort TRAITS.tsv --covariates age,sex,pc1|none --missing exclude|error
          --transform none|log|residual-int|log-residual-int|trait-int [--rank-method midpoint|blom]
          [--bfile PREFIX --genome-build GRCh37|GRCh38] [--condition-list IDS.txt]
          [--initial-p 5e-8 --conditional-p 1e-6 --max-steps 10] --out NEW
          [--trait-covariates MAP.tsv] [--adjust global-bh]
        plink-tools --task quantitative --engine native --model adjust
          --associations TESTS.tsv [--total-tests N] --out NEW
        TSV order is fid, iid, declared numeric covariates, then quantitative traits.
        no-snp reports joint covariate tests. prepare writes fixed rank-normalized residuals.
        scan and stepwise take a single trait and an autosomal PLINK BED set.
        scan-all and stepwise-all analyze each trait independently from the same BED set.
        Optional MAP columns are trait and covariates (ordered subset or none).
        trait-int ranks before joint regression. residual-int ranks covariate residuals.
        Global BH pools reportable scan-all tests only. For published tables supply trait,
        id and p to adjust. Use --total-tests only for a known leading subset.
        stepwise selects one lead per round over the entire input, using strict P thresholds.
        Use one defined search region per run. Check rounds.tsv, issues.tsv and WARNINGS.md.
        See docs/literature/plink-quantitative.md for models and validation.
        """;

    record Person(PlinkGlmInputs.Id id, int index, double[] cov, double[] traits) {}
    record Data(List<Person> people, List<String> cov, List<String> traits) {}
    record Plan(String model, String transform, String rank, String missing,
                        double initial, double conditional, int steps) {
        boolean batch() { return model.endsWith("-all"); }
        boolean forward() { return model.startsWith("stepwise"); }
        boolean scan() { return model.startsWith("scan") || forward(); }
        boolean beforeFit() { return transform.equals("trait-int"); }
        boolean rankFirst() { return transform.endsWith("-int"); }
    }

    private static double threshold(Map<String,String> options, String key) throws IOException {
        double value = PlinkGlmInputs.numeric(required(options, key));
        if (!(value > 0 && value <= 1)) throw new IOException("Require 0 < --" + key + " <= 1");
        return value;
    }

    private static Plan plan(Map<String,String> o) throws IOException {
        PlinkToolsCli.validateOptions(o, ALLOWED);
        if (!required(o, "engine").equals("native")) throw new IOException("Use --engine native");
        String model = required(o, "model"), transform = required(o, "transform"), missing = required(o, "missing");
        if (!Set.of("no-snp", "prepare", "scan", "stepwise", "scan-all", "stepwise-all").contains(model))
            throw new IOException("Choose --model no-snp, prepare, scan, stepwise, scan-all, stepwise-all or adjust");
        if (!Set.of("none", "log", "residual-int", "log-residual-int", "trait-int").contains(transform))
            throw new IOException("Choose a supported --transform");
        if (!Set.of("error", "exclude").contains(missing)) throw new IOException("Specify --missing error or exclude");
        if (o.containsKey("associations") || o.containsKey("total-tests"))
            throw new IOException("Use --associations and --total-tests only with --model adjust");
        if (!model.endsWith("-all") && (o.containsKey("trait-covariates") || transform.equals("trait-int")))
            throw new IOException("Use --trait-covariates and trait-int only in scan-all or stepwise-all");
        if (o.containsKey("adjust") && !(model.equals("scan-all") && "global-bh".equals(o.get("adjust"))))
            throw new IOException("Use --adjust global-bh only in scan-all. Stepwise tests are selected adaptively");
        boolean rank = transform.endsWith("-int");
        if (rank != o.containsKey("rank-method") || rank && !Set.of("midpoint", "blom").contains(o.get("rank-method")))
            throw new IOException("Supply --rank-method midpoint or blom only with rank normalization");
        if (model.equals("no-snp") && rank)
            throw new IOException("For no-snp on residual ranks, run prepare first and supply transformed traits with --transform none");
        if (model.equals("prepare") && !rank) throw new IOException("Use residual-int or log-residual-int for prepare");
        if (o.containsKey("condition-list") && model.equals("prepare"))
            throw new IOException("Use conditions in a scan or an unranked no-snp fit");
        boolean bed = model.startsWith("scan") || model.startsWith("stepwise") || o.containsKey("condition-list");
        if (bed != o.containsKey("bfile") || bed != o.containsKey("genome-build")
                || bed && !Set.of("GRCh37", "GRCh38").contains(o.get("genome-build")))
            throw new IOException("Provide --bfile and --genome-build GRCh37 or GRCh38 only for genotype analyses");
        boolean forward = model.startsWith("stepwise");
        for (String key : List.of("initial-p", "conditional-p", "max-steps"))
            if (forward != o.containsKey(key)) throw new IOException("Set --" + key + " only for stepwise");
        int steps = forward ? Integer.parseInt(required(o, "max-steps")) : 0;
        if (forward && (steps < 1 || steps > 32)) throw new IOException("Use --max-steps within 1..32");
        return new Plan(model, transform, o.get("rank-method"), missing,
                forward ? threshold(o, "initial-p") : 1, forward ? threshold(o, "conditional-p") : 1, steps);
    }

    static int run(PlinkToolsCli.Parsed parsed, PrintStream out, PrintStream err) {
        var o = parsed.options();
        return VariantScoreAnalysis.execute("plink-tools", "quantitative", o, out, err, (dir, manifest, warnings) -> {
            if ("adjust".equals(o.get("model"))) {
                PlinkGlobalBh.adjust(o, parsed.recipeSha256(), dir, manifest, warnings);
                return;
            }
            Plan plan = plan(o);
            var cov = PlinkGlmInputs.covariates(required(o, "covariates"));
            if (cov.size() > 64) throw new IOException("At most 64 covariates");
            var files = new LinkedHashMap<String,Path>();
            for (String key : List.of("cohort", "condition-list", "options-file", "trait-covariates"))
                if (o.containsKey(key)) files.put(key, Path.of(required(o, key)));
            Path prefix = o.containsKey("bfile") ? Path.of(required(o, "bfile")) : null;
            if (prefix != null) for (String ext : List.of("bed", "bim", "fam")) files.put(ext, Path.of(prefix + "." + ext));
            var hashes = new LinkedHashMap<String,String>();
            for (var entry : files.entrySet()) {
                Path path = entry.getValue();
                if (!Files.exists(path)) throw new NoSuchFileException(path.toString());
                long limit = switch (entry.getKey()) {
                    case "bed" -> 8L << 30;
                    case "bim", "fam" -> 1L << 30;
                    case "trait-covariates" -> 40L << 20;
                    case "cohort" -> 256L << 20;
                    default -> 1L << 20;
                };
                if (!Files.isRegularFile(path) || Files.size(path) > limit)
                    throw new IOException("Check input type and size for " + entry.getKey());
                hashes.put(entry.getKey(), hash(path));
            }
            if (!Objects.equals(parsed.recipeSha256(), hashes.get("options-file")))
                throw new IOException("Options file changed during parsing");
            manifest.put("input_sha256", hashes);
            var ids = new LinkedHashSet<String>();
            if (files.containsKey("condition-list")) {
                for (String s : Files.readAllLines(files.get("condition-list"))) {
                    if (!s.matches("[^\\s]{1,1000}") || !ids.add(s) || ids.size() > 64)
                        throw new IOException("List one unique conditioning variant ID per line, at most 64");
                }
                if (ids.isEmpty()) throw new IOException("Supply at least one conditioning ID");
            }
            if (plan.model.equals("no-snp") && ids.isEmpty() && cov.isEmpty())
                throw new IOException("no-snp requires covariates or a condition list");
            if (ids.size() + cov.size() + plan.steps > 96)
                throw new IOException("Limit the total number of predictors and forward additions to 96");
            var bounds = new PlinkBedDataset.Limits(100000, 6000000, 64, 1L << 30, 256L << 20, 16384);
            try (var bed = prefix == null ? null : PlinkBedDataset.open(prefix, ids, bounds)) {
                var fixed = new LinkedHashMap<String,double[]>();
                if (bed != null) {
                    var byId = new HashMap<String,PlinkBedDataset.Variant>();
                    for (var v : bed.selectedVariants()) byId.put(v.id(), v);
                    for (String id : ids) {
                        if (cov.contains(id)) throw new IOException("Condition and covariate share name " + id);
                        var v = byId.get(id);
                        validate(v);
                        fixed.put(id, bed.readAllele1Dosages(v));
                    }
                    manifest.put("counted_allele", "BIM A1");
                    manifest.put("initial_conditions", List.copyOf(ids));
                }
                Data data = read(files.get("cohort"), cov, bed, plan);
                int[][] selected = mapping(files.get("trait-covariates"), data);
                analyze(dir, plan, data, selected, fixed, bed, files.get("bim"), manifest, warnings, o.containsKey("adjust"));
            }
            PlinkGlmInputs.verify(files, hashes);
        });
    }

    private static Data read(Path file, List<String> cov, PlinkBedDataset bed, Plan plan) throws IOException {
        var key = new HashMap<PlinkGlmInputs.Id,Integer>();
        if (bed != null) {
            int ordinal = 0;
            for (var s : bed.samples()) key.put(new PlinkGlmInputs.Id(s.familyId(), s.individualId()), ordinal++);
        }
        var people = new ArrayList<Person>();
        try (var input = PlinkGlmInputs.limited(file, 256L << 20)) {
            String header = PlinkGlmInputs.line(input, 1 << 20);
            if (header == null) throw new IOException("Empty cohort");
            var names = List.of(header.split("\t", -1));
            int offset = 2 + cov.size();
            if (names.size() <= offset || !names.subList(0, 2).equals(List.of("fid", "iid"))
                    || !names.subList(2, offset).equals(cov))
                throw new IOException("Expected fid, iid, declared covariates and at least one quantitative trait");
            var distinct = new TreeSet<String>(String.CASE_INSENSITIVE_ORDER);
            for (String name : names)
                if (!name.matches("[A-Za-z0-9][A-Za-z0-9_.:-]{0,127}") || !distinct.add(name))
                    throw new IOException("Require unique simple column names");
            var traits = names.subList(offset, names.size());
            if (traits.size() > 4096 || plan.scan() && !plan.batch() && traits.size() != 1)
                throw new IOException("Supply one trait for scan or stepwise, up to 4096 for batch models");
            var seen = new HashSet<PlinkGlmInputs.Id>();
            for (String line; (line = PlinkGlmInputs.line(input, 1 << 20)) != null;) {
                if (people.size() >= 100000 || (people.size()+1L) * names.size() > 8000000)
                    throw new IOException("Cohort exceeds 100000 rows or eight million fields. Split the traits");
                String[] f = line.split("\t", -1);
                if (f.length != names.size() || !f[0].matches("\\S+") || !f[1].matches("\\S+"))
                    throw new IOException("Check trait table width and FID/IID");
                var id = new PlinkGlmInputs.Id(f[0], f[1]);
                if (!seen.add(id) || bed != null && !key.containsKey(id)) throw new IOException("Duplicate or unknown FID/IID");
                double[] c = new double[cov.size()], y = new double[traits.size()];
                for (int j = 2; j < f.length; j++) {
                    double v = PlinkStrata.number(f[j], plan.missing);
                    if (j < offset) c[j-2] = v;
                    else {
                        if (plan.transform.startsWith("log") && v <= 0) throw new IOException("Use positive inputs for log transformation");
                        y[j-offset] = plan.transform.startsWith("log") ? Math.log(v) : v;
                    }
                }
                people.add(new Person(id, bed == null ? people.size() : key.get(id), c, y));
            }
            if (people.isEmpty() || bed != null && people.size() != key.size())
                throw new IOException("Supply all samples exactly once and match the FAM pairs");
            if (bed != null) people.sort(Comparator.comparingInt(Person::index));
            return new Data(people, cov, traits);
        }
    }

    private static int[][] mapping(Path path, Data data) throws IOException {
        int[][] map = new int[data.traits.size()][];
        if (path == null) {
            int[] all = java.util.stream.IntStream.range(0, data.cov.size()).toArray();
            Arrays.fill(map, all);
            return map;
        }
        try (var rows = PlinkGlmInputs.limited(path, 40L << 20)) {
            if (!"trait\tcovariates".equals(PlinkGlmInputs.line(rows, 16384)))
                throw new IOException("Use a trait and covariates TSV header for --trait-covariates");
            for (String line; (line = PlinkGlmInputs.line(rows, 16384)) != null;) {
                String[] fields = line.split("\t", -1);
                int t = data.traits.indexOf(fields[0]);
                if (fields.length != 2 || t < 0 || map[t] != null)
                    throw new IOException("List each cohort trait exactly once in --trait-covariates");
                var names = PlinkGlmInputs.covariates(fields[1]);
                int[] indices = new int[names.size()];
                for (int i = 0; i < indices.length; i++) {
                    indices[i] = data.cov.indexOf(names.get(i));
                    if (indices[i] < 0 || i > 0 && indices[i] <= indices[i-1])
                        throw new IOException("Use a subset of --covariates in header order or none for " + fields[0]);
                }
                map[t] = indices;
            }
        }
        for (int j = 0; j < map.length; j++) if (map[j] == null)
            throw new IOException("Missing covariate mapping for " + data.traits.get(j));
        return map;
    }

    private static double[] normalize(double[] values, String rank) {
        for (int i = 0; i < values.length; i++) if (values[i] == 0) values[i] = 0.0;
        return rank.equals("blom") ? OmicsTransforms.rankInverseNormal().apply(values)
                : GenesisRankNormalisation.normalize(values,
                        new GenesisRankNormalisation.Limits(values.length, 65536L+512L*values.length)).scores();
    }

    private static void analyze(Path dir, Plan plan, Data data, int[][] selected, LinkedHashMap<String,double[]> fixed,
            PlinkBedDataset bed, Path bim, Map<String,Object> manifest, List<String> warnings, boolean adjust) throws Exception {
        var active = new ArrayList<Integer>();
        int failed = 0;
        long dropped = 0;
        try (var counts = output(dir, "traits.tsv", "trait", "total", "complete", "excluded", "status");
             var effects = output(dir, "covariates.tsv", "trait", "stage", "term", "n", "df", "beta", "se",
                     "t", "p", "neg_log10_p");
             var issues = output(dir, "issues.tsv", "trait", "round", "variant", "n", "reason")) {
            for (int j = 0; j < data.traits.size(); j++) {
                String trait = data.traits.get(j);
                // A scan always fixes the transformed outcome before removing missing genotypes.
                boolean useFixed = plan.model.equals("no-snp");
                int[] columns = selected[j];
                List<String> terms = new ArrayList<>();
                for (int column : columns) terms.add(data.cov.get(column));
                if (useFixed) terms.addAll(fixed.keySet());
                var complete = new ArrayList<Person>();
                for (var p : data.people) {
                    boolean ok = Double.isFinite(p.traits[j]);
                    for (int column : columns) ok &= Double.isFinite(p.cov[column]);
                    if (useFixed) for (var g : fixed.values()) ok &= Double.isFinite(g[p.index]);
                    if (ok) complete.add(p);
                    else p.traits[j] = Double.NaN;
                }
                int n = complete.size(), omitted = data.people.size() - n;
                dropped += omitted;
                try {
                    if (n <= terms.size()+1) throw new IOException("INSUFFICIENT_DF");
                    if (plan.beforeFit()) {
                        double[] values = new double[n];
                        for (int i = 0; i < n; i++) values[i] = complete.get(i).traits[j];
                        double[] z = normalize(values, plan.rank);
                        for (int i = 0; i < n; i++) complete.get(i).traits[j] = z[i];
                    } else if (plan.rankFirst() || useFixed) {
                        double[] y = new double[n];
                        double[][] x = new double[n][terms.size()+1];
                        for (int i = 0; i < n; i++) {
                            var p = complete.get(i);
                            y[i] = p.traits[j];
                            x[i][0] = 1;
                            int h = 1;
                            for (int column : columns) x[i][h++] = p.cov[column];
                            if (useFixed) for (var g : fixed.values()) x[i][h++] = g[p.index];
                        }
                        var fit = regress(y, x);
                        if (plan.rankFirst()) {
                            double[] z = normalize(fit.residuals(), plan.rank);
                            for (int i = 0; i < n; i++) complete.get(i).traits[j] = z[i];
                        }
                        var estimates = new ArrayList<PlinkStrata.Estimate>();
                        double[] b = fit.coefficients(), se = fit.standardErrors();
                        int df = fit.residualDegreesOfFreedom();
                        for (int i = 1; i < b.length; i++) estimates.add(PlinkStrata.estimate("linear", b[i], se[i], df));
                        for (int i = 0; i < terms.size(); i++) {
                            var e = estimates.get(i);
                            effects.printRecord(trait, plan.transform.startsWith("log") ? "log" : "input",
                                    terms.get(i), n, df, e.beta(), e.se(), e.beta()/e.se(),
                                    probability(e.lp()), -e.lp()/Math.log(10));
                        }
                    }
                } catch (IllegalArgumentException | IOException invalid) {
                    if (plan.scan() && !plan.batch()) throw invalid;
                    for (var p : data.people) p.traits[j] = Double.NaN;
                    counts.printRecord(trait, data.people.size(), n, omitted, "UNREPORTABLE");
                    issues.printRecord(trait, "NA", "NA", n, invalid.getMessage());
                    failed++;
                    continue;
                }
                active.add(j);
                counts.printRecord(trait, data.people.size(), n, omitted, "OK");
            }
            if (failed == data.traits.size())
                throw new IOException("No usable trait. Check complete cases, design rank and residual variation");
            if (failed > 0) warnings.add("WARNING. " + failed + " traits withheld. Review issues.tsv for rank, sample or variation failures.");
            if (dropped > 0) warnings.add("WARNING. Excluded " + dropped + " sample-trait pairs. Check traits.tsv before comparing effects.");
            manifest.put("withheld_traits", failed);
            if (plan.rankFirst()) {
                var names = new ArrayList<>(List.of("fid", "iid"));
                names.addAll(data.traits);
                try (var table = output(dir, "transformed.tsv", names.toArray(String[]::new))) {
                    for (var p : data.people) {
                        Object[] fields = new Object[names.size()];
                        fields[0] = p.id.fid();
                        fields[1] = p.id.iid();
                        for (int j = 0; j < p.traits.length; j++)
                            fields[j+2] = Double.isNaN(p.traits[j]) ? "NA" : p.traits[j];
                        table.printRecord(fields);
                    }
                }
            }
            if (plan.scan()) {
                var designs = new LinkedHashMap<String,List<String>>();
                for (int j = 0; j < selected.length; j++)
                    designs.put(data.traits.get(j), Arrays.stream(selected[j]).mapToObj(data.cov::get).toList());
                manifest.put("trait_covariates", designs);
                PlinkQuantitativeScan.run(dir, plan, data, selected, active, fixed, bed, bim, issues, warnings, manifest);
                if (adjust) PlinkGlobalBh.scan(dir, manifest, warnings);
            }
        }
    }

    private static org.jlinalg.ols.OlsResult regress(double[] y, double[][] x) throws IOException {
        var fit = Ols.fit(y, x, OlsOptions.defaults(), BackendPolicy.CPU);
        double spread = 0;
        for (double v : y) spread = Math.max(spread, Math.abs(v-y[0]));
        if (fit.rankDeficient() || !Double.isFinite(fit.residualSumOfSquares()) || !(spread > 0)
                || !(Math.sqrt(fit.residualSumOfSquares()) > 1e-12*spread))
            throw new IOException("CHECK_RANK_OR_RESIDUAL_VARIATION");
        return fit;
    }

    static Object probability(double lp) {
        double p = Math.exp(lp);
        return p == 0 ? "NA" : p;
    }

    static void validate(PlinkBedDataset.Variant v) throws IOException {
        if (!v.chromosome().matches("[1-9]|1[0-9]|2[0-2]") || !v.allele1().matches("[ACGT]{1,1000}")
                || !v.allele2().matches("[ACGT]{1,1000}") || !v.resolvedAlleles() || v.position() < 1
                || v.id().equals(".") || v.id().length() > 1000)
            throw new IOException("Check autosome, position, variant ID and DNA alleles for " + v.id());
    }
}
