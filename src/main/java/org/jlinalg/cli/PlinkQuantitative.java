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
            "initial-p", "conditional-p", "max-steps", "out", "options-file");
    static final String HELP = """
        plink-tools --task quantitative --engine native --model no-snp|prepare|scan|stepwise
          --cohort TRAITS.tsv --covariates age,sex,pc1|none --missing exclude|error
          --transform none|log|residual-int|log-residual-int [--rank-method midpoint|blom]
          [--bfile PREFIX --genome-build GRCh37|GRCh38] [--condition-list IDS.txt]
          [--initial-p 5e-8 --conditional-p 1e-6 --max-steps 10] --out NEW
        TSV order is fid, iid, declared numeric covariates, then quantitative traits.
        no-snp reports joint covariate tests. prepare writes fixed rank-normalized residuals.
        scan and stepwise take a single trait and an autosomal PLINK BED set.
        stepwise selects one lead per round over the entire input, using strict P thresholds.
        Use one defined search region per run. Check rounds.tsv, issues.tsv and WARNINGS.md.
        See docs/literature/plink-quantitative.md for models and validation.
        """;

    private record Person(PlinkGlmInputs.Id id, int index, double[] cov, double[] traits) {}
    private record Data(List<Person> people, List<String> cov, List<String> traits) {}
    private record Plan(String model, String transform, String rank, String missing,
                        double initial, double conditional, int steps) {
        boolean scan() { return model.equals("scan") || model.equals("stepwise"); }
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
        if (!Set.of("no-snp", "prepare", "scan", "stepwise").contains(model))
            throw new IOException("Choose --model no-snp, prepare, scan or stepwise");
        if (!Set.of("none", "log", "residual-int", "log-residual-int").contains(transform))
            throw new IOException("Choose a supported --transform");
        if (!Set.of("error", "exclude").contains(missing)) throw new IOException("Specify --missing error or exclude");
        boolean rank = transform.endsWith("-int");
        if (rank != o.containsKey("rank-method") || rank && !Set.of("midpoint", "blom").contains(o.get("rank-method")))
            throw new IOException("Supply --rank-method midpoint or blom only with residual normalization");
        if (model.equals("no-snp") && rank)
            throw new IOException("For no-snp on residual ranks, run prepare first and supply transformed traits with --transform none");
        if (model.equals("prepare") && !rank) throw new IOException("Use residual-int or log-residual-int for prepare");
        if (o.containsKey("condition-list") && model.equals("prepare"))
            throw new IOException("Use conditions in a scan or an unranked no-snp fit");
        boolean bed = model.equals("scan") || model.equals("stepwise") || o.containsKey("condition-list");
        if (bed != o.containsKey("bfile") || bed != o.containsKey("genome-build")
                || bed && !Set.of("GRCh37", "GRCh38").contains(o.get("genome-build")))
            throw new IOException("Provide --bfile and --genome-build GRCh37 or GRCh38 only for genotype analyses");
        boolean forward = model.equals("stepwise");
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
            Plan plan = plan(o);
            var cov = PlinkGlmInputs.covariates(required(o, "covariates"));
            if (cov.size() > 64) throw new IOException("At most 64 covariates");
            var files = new LinkedHashMap<String,Path>();
            for (String key : List.of("cohort", "condition-list", "options-file"))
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
                analyze(dir, plan, data, fixed, bed, files.get("bim"), manifest, warnings);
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
            if (traits.size() > 4096 || plan.scan() && traits.size() != 1)
                throw new IOException("Supply one trait for scan or stepwise, up to 4096 for prepare or no-snp");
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

    private static void analyze(Path dir, Plan plan, Data data, LinkedHashMap<String,double[]> fixed,
            PlinkBedDataset bed, Path bim, Map<String,Object> manifest, List<String> warnings) throws Exception {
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
                List<String> terms = new ArrayList<>(data.cov);
                if (useFixed) terms.addAll(fixed.keySet());
                var complete = new ArrayList<Person>();
                for (var p : data.people) {
                    boolean ok = Double.isFinite(p.traits[j]);
                    for (double v : p.cov) ok &= Double.isFinite(v);
                    if (useFixed) for (var g : fixed.values()) ok &= Double.isFinite(g[p.index]);
                    if (ok) complete.add(p);
                    else p.traits[j] = Double.NaN;
                }
                int n = complete.size(), omitted = data.people.size() - n;
                dropped += omitted;
                try {
                    if (n <= terms.size()+1) throw new IOException("INSUFFICIENT_DF");
                    if (plan.rankFirst() || useFixed) {
                        double[] y = new double[n];
                        double[][] x = new double[n][terms.size()+1];
                        for (int i = 0; i < n; i++) {
                            var p = complete.get(i);
                            y[i] = p.traits[j];
                            x[i][0] = 1;
                            System.arraycopy(p.cov, 0, x[i], 1, p.cov.length);
                            int h = 1+p.cov.length;
                            if (useFixed) for (var g : fixed.values()) x[i][h++] = g[p.index];
                        }
                        var fit = regress(y, x);
                        if (plan.rankFirst()) {
                            double[] values = fit.residuals();
                            for (int i = 0; i < n; i++) if (values[i] == 0) values[i] = 0.0;
                            double[] z = plan.rank.equals("blom") ? OmicsTransforms.rankInverseNormal().apply(values)
                                    : GenesisRankNormalisation.normalize(values,
                                            new GenesisRankNormalisation.Limits(n, 65536L+512L*n)).scores();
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
                    if (plan.scan()) throw invalid;
                    for (var p : data.people) p.traits[j] = Double.NaN;
                    counts.printRecord(trait, data.people.size(), n, omitted, "UNREPORTABLE");
                    issues.printRecord(trait, "NA", "NA", n, invalid.getMessage());
                    failed++;
                    continue;
                }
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
            if (plan.scan()) scan(dir, plan, data, fixed, bed, bim, issues, warnings, manifest);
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

    private static Object probability(double lp) {
        double p = Math.exp(lp);
        return p == 0 ? "NA" : p;
    }

    private static void validate(PlinkBedDataset.Variant v) throws IOException {
        if (!v.chromosome().matches("[1-9]|1[0-9]|2[0-2]") || !v.allele1().matches("[ACGT]{1,1000}")
                || !v.allele2().matches("[ACGT]{1,1000}") || !v.resolvedAlleles() || v.position() < 1
                || v.id().equals(".") || v.id().length() > 1000)
            throw new IOException("Check autosome, position, variant ID and DNA alleles for " + v.id());
    }

    private static PlinkStrata.Panel panel(Data data, boolean adjusted, Map<String,double[]> fixed) {
        var eligible = new ArrayList<PlinkStrata.Row>();
        int base = adjusted ? 0 : data.cov.size();
        for (var p : data.people) {
            if (!Double.isFinite(p.traits[0])) continue;
            var predictors = new double[base + fixed.size()];
            System.arraycopy(p.cov, 0, predictors, 0, base);
            boolean ok = true;
            int j = base;
            for (var g : fixed.values()) {
                predictors[j++] = g[p.index];
                ok &= Double.isFinite(g[p.index]);
            }
            if (ok) eligible.add(new PlinkStrata.Row(p.index, "all", p.traits[0], predictors));
        }
        return new PlinkStrata.Panel("all", "base", base + fixed.size(), eligible);
    }

    private static double[] dosage(PlinkBedDataset bed, long ordinal) throws IOException {
        byte[] packed = bed.readPackedRow(ordinal);
        double[] g = new double[bed.samples().size()];
        for (int i = 0; i < g.length; i++) {
            int code = (packed[i/4] >>> (2*(i%4))) & 3;
            g[i] = switch (code) { case 0 -> 2; case 2 -> 1; case 3 -> 0; default -> Double.NaN; };
        }
        return g;
    }

    /** The entire BED set competes in a round. Never select separate winners by file chunk. */
    private static void scan(Path dir, Plan plan, Data data, LinkedHashMap<String,double[]> fixed,
            PlinkBedDataset bed, Path bim, VariantScoreAnalysis.TableWriter issues, List<String> warnings,
            Map<String,Object> manifest) throws Exception {
        String trait = data.traits.get(0);
        long passed = 0, failed = 0;
        try (var results = output(dir, "results.tsv", "trait", "round", "chr", "pos", "id", "a1", "a2",
                     "n", "df", "beta", "se", "t", "p", "neg_log10_p");
             var rounds = output(dir, "rounds.tsv", "trait", "round", "conditions", "eligible", "tested",
                     "withheld", "best", "best_p", "threshold", "decision");
             var terms = output(dir, "conditions.tsv", "round", "order", "id")) {
            for (int round = 1; ; round++) {
                var panel = panel(data, plan.rankFirst(), fixed);
                int seq = 0;
                for (String id : fixed.keySet()) terms.printRecord(round, ++seq, id);
                double threshold = fixed.isEmpty() ? plan.initial : plan.conditional;
                int good = 0, bad = 0;
                PlinkBedDataset.Variant best = null;
                double bestLog = Double.POSITIVE_INFINITY;
                long ordinal = 0;
                // Store only IDs for duplicate detection, and one decoded variant at a time.
                Set<String> seen = round == 1 ? new HashSet<>() : null;
                try (var in = PlinkGlmInputs.limited(bim, 1L << 30)) {
                    for (String s; (s = PlinkGlmInputs.line(in, 16384)) != null;) {
                        if (s.isBlank()) continue;
                        String[] f = s.strip().split("[ \\t]+");
                        if (f.length != 6 || seen != null && !seen.add(f[1]))
                            throw new IOException("Check BIM format and unique variant IDs");
                        var v = new PlinkBedDataset.Variant(f[0], f[1], Long.parseLong(f[3]), f[4], f[5], ordinal++);
                        validate(v);
                        if (fixed.containsKey(v.id())) continue;
                        double[] g = dosage(bed, v.ordinal());
                        int n = 0;
                        for (var r : panel.complete()) if (Double.isFinite(g[r.index()])) n++;
                        int df = n-panel.terms()-2;
                        PlinkStrata.Estimate e;
                        try {
                            if (df <= 0) throw new IOException("INSUFFICIENT_DF");
                            e = PlinkStrata.fit(panel, panel.terms(), g, n, "linear");
                        } catch (IOException invalid) {
                            issues.printRecord(trait, round, v.id(), n, invalid.getMessage());
                            bad++;
                            continue;
                        }
                        good++;
                        results.printRecord(trait, round, v.chromosome(), v.position(), v.id(), v.allele1(),
                                v.allele2(), n, df, e.beta(), e.se(), e.beta()/e.se(),
                                probability(e.lp()), -e.lp()/Math.log(10));
                        if (e.lp() < bestLog) {
                            bestLog = e.lp();
                            best = v;
                        }
                    }
                }
                if (ordinal != bed.variantCount()) throw new IOException("BIM changed during analysis");
                passed += good;
                failed += bad;
                String decision;
                if (good == 0) decision = bad == 0 ? "EXHAUSTED" : "NO_USABLE_TESTS";
                else if (plan.model.equals("scan")) decision = "SCAN";
                else if (bestLog >= Math.log(threshold)) decision = "STOP_THRESHOLD";
                else if (round > plan.steps) decision = "STEP_LIMIT";
                else decision = "ADD";
                rounds.printRecord(trait, round, seq, panel.complete().size(), good, bad,
                        best == null ? "NA" : best.id(), best == null ? "NA" : probability(bestLog),
                        plan.model.equals("scan") ? "NA" : threshold, decision);
                if (decision.equals("STEP_LIMIT") || decision.equals("NO_USABLE_TESTS"))
                    warnings.add("WARNING. Conditional search incomplete (" + decision
                            + "). Check rounds.tsv and issues.tsv. Review rank, missing calls and --max-steps.");
                if (!decision.equals("ADD")) break;
                fixed.put(best.id(), dosage(bed, best.ordinal()));
            }
        }
        if (passed == 0) throw new IOException("No reportable marker. Check fixed IDs, sample count, variation and rank");
        if (failed > 0) warnings.add("WARNING. " + failed + " marker tests withheld. Check issues.tsv for exclusions before interpreting leads.");
        manifest.put("reportable_tests", passed);
        manifest.put("withheld_tests", failed);
    }
}
