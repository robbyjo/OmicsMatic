/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;

import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import jdistlib.Normal;
import jdistlib.T;
import org.jlinalg.genetics.PlinkBedDataset;

import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.RegenieQt.dot;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Additive autosomal hard calls. Every panel has its own complete-case mask. */
final class PlinkStrata {
    private PlinkStrata() {}

    static final Set<String> ALLOWED = Set.of("task", "engine", "model", "bfile", "cohort",
            "binary-coding", "contrasts", "genome-build", "missing", "covariates", "stratify",
            "adjust-quadratic", "out", "options-file", "maximum-cells");
    static final String HELP = """
        plink-tools --task glm --engine native --bfile PREFIX --cohort TABLE.tsv
          --model linear|logistic|firth|firth-fallback [--binary-coding 0/1|1/2]
          --covariates none|age,pc1,pc2 [--stratify group] [--adjust-quadratic bmi]
          --missing error|exclude --genome-build GRCh37|GRCh38 --out NEW
          [--maximum-cells 100000000] [--options-file RECIPE.json]
        Java additive regression on BED autosomes 1..22. No installation required.
        Use the exact TSV header fid iid phenotype [group] [base covariates] [bmi].
        Supply every FAM pair once. NA is missing.
        For overlapping binary groups use --contrasts before11,after10,before9
        instead of --stratify. Replace phenotype in the header with those columns.
        A dot means outside the contrast. Check membership.tsv and overlap.tsv.
        See docs/literature/plink-contrasts.md before combining estimates.
        Each stratum has a base fit and optionally another adding bmi and bmi squared.
        The effect counts BIM A1. Linear tests use Student t. Binary tests use Wald z
        for log odds, including Firth. Check issues.tsv and WARNINGS.md before use.
        See docs/literature/plink-strata.md for limits and fallback rules.
        """;

    static int run(PlinkToolsCli.Parsed parsed, PrintStream out, PrintStream err) {
        var o = parsed.options();
        return VariantScoreAnalysis.execute("plink-tools", "glm", o, out, err, (dir, manifest, warnings) -> {
            PlinkToolsCli.validateOptions(o, ALLOWED);
            var model = required(o, "model");
            if (!Set.of("linear", "logistic", "firth", "firth-fallback").contains(model))
                throw new IOException("Choose linear, logistic, firth or firth-fallback");
            boolean binary = !model.equals("linear");
            String coding = binary ? required(o, "binary-coding") : "quantitative";
            if (binary ? !Set.of("0/1", "1/2").contains(coding) : o.containsKey("binary-coding"))
                throw new IOException("Specify --binary-coding 0/1 or 1/2 only for binary outcomes");
            String missing = required(o, "missing");
            if (!Set.of("error", "exclude").contains(missing))
                throw new IOException("Choose --missing error or exclude");
            if (!Set.of("GRCh37", "GRCh38").contains(required(o, "genome-build")))
                throw new IOException("Specify GRCh37 or GRCh38");
            long limit = Long.parseLong(o.getOrDefault("maximum-cells", "100000000"));
            if (limit < 1 || limit > 100000000) throw new IOException("Set --maximum-cells within 1..100000000");
            var cov = PlinkGlmInputs.covariates(required(o, "covariates"));
            boolean grouped = o.containsKey("stratify"), adjusted = o.containsKey("adjust-quadratic");
            var columns = new ArrayList<>(List.of("fid", "iid", "phenotype"));
            if (grouped) columns.add(required(o, "stratify"));
            columns.addAll(cov);
            if (adjusted) columns.add(required(o, "adjust-quadratic"));
            if (cov.size() + (adjusted ? 2 : 0) > 32) throw new IOException("Use at most 32 covariate terms");
            var names = new TreeSet<String>(String.CASE_INSENSITIVE_ORDER);
            for (String column : columns) {
                if (!column.matches("[A-Za-z][A-Za-z0-9_]{0,63}") || !names.add(column))
                    throw new IOException("Supply distinct simple column names for all roles");
            }

            List<String> contrasts = List.of();
            if (o.containsKey("contrasts")) {
                if (grouped || !binary)
                    throw new IOException("Use --contrasts for binary outcomes without --stratify");
                contrasts = PlinkContrasts.names(required(o, "contrasts"), columns.subList(3, columns.size()));
            }

            Path prefix = Path.of(required(o, "bfile")), cohort = Path.of(required(o, "cohort"));
            var files = new LinkedHashMap<String,Path>();
            for (String ext : List.of("bed", "bim", "fam")) files.put(ext, Path.of(prefix + "." + ext));
            files.put("cohort", cohort);
            if (parsed.recipeSha256() != null) files.put("recipe", Path.of(required(o, "options-file")));
            var hashes = new LinkedHashMap<String,String>();
            for (var e : files.entrySet()) {
                if (!Files.exists(e.getValue())) throw new NoSuchFileException(e.getValue().toString());
                long cap = e.getKey().equals("bed") ? 128L << 20 : 64L << 20;
                if (!Files.isRegularFile(e.getValue()) || Files.size(e.getValue()) > cap)
                    throw new IOException("Check file type and byte limit for " + e.getKey());
                hashes.put(e.getKey(), hash(e.getValue()));
            }
            if (!Objects.equals(parsed.recipeSha256(), hashes.get("recipe")))
                throw new IOException("Recipe changed during parsing");
            manifest.put("input_sha256", hashes);
            manifest.put("effect_allele", "BIM A1");
            manifest.put("model", model);
            manifest.put("phenotype_coding", coding);
            var ids = new LinkedHashSet<String>();
            try (var in = PlinkGlmInputs.limited(files.get("bim"), 64L << 20)) {
                for (String s; (s = PlinkGlmInputs.line(in, 16384)) != null;) {
                    if (s.isBlank()) continue;
                    String[] f = s.strip().split("[ \\t]+");
                    if (f.length != 6 || !ids.add(f[1]) || ids.size() > 250000)
                        throw new IOException("Supply six BIM fields with unique IDs and at most 250000 variants");
                }
            }
            var bounds = new PlinkBedDataset.Limits(100000, 250000, 250000, 64L << 20, 256L << 20, 16384);
            try (var bed = PlinkBedDataset.open(prefix, ids, bounds)) {
                if (bed.variantCount() * bed.samples().size() > limit)
                    throw new IOException("BED exceeds --maximum-cells. Split the variants");
                var groups = contrasts.isEmpty() ? read(bed.samples(), cohort, columns, grouped, coding, missing)
                        : PlinkContrasts.read(cohort, bed.samples().stream()
                                .map(s -> new PlinkGlmInputs.Id(s.familyId(), s.individualId())).toList(),
                                contrasts, columns.subList(3, columns.size()), coding, missing);
                if (bed.variantCount() * groups.size() * (adjusted ? 2 : 1) > 2000000)
                    throw new IOException("Split variants or strata to fit the two million test limit");
                scan(dir, bed, groups, cov.size(), adjusted, model, !contrasts.isEmpty(), warnings, manifest);
            }
            PlinkGlmInputs.verify(files, hashes);
        });
    }

    record Row(int index, String group, double y, double[] covariates) {}
    record Panel(String group, String name, int terms, List<Row> complete) {}

    private static Map<String,List<Row>> read(List<PlinkBedDataset.Sample> samples, Path cohort,
            List<String> columns, boolean grouped, String coding, String missing) throws IOException {
        var index = new HashMap<PlinkGlmInputs.Id,Integer>();
        for (int i = 0; i < samples.size(); i++) {
            var s = samples.get(i);
            index.put(new PlinkGlmInputs.Id(s.familyId(), s.individualId()), i);
        }
        Row[] ordered = new Row[samples.size()];
        try (var input = PlinkGlmInputs.limited(cohort, 64L << 20)) {
            if (!String.join("\t", columns).equals(PlinkGlmInputs.line(input, 16384)))
                throw new IOException("Use the exact TSV header " + String.join(" ", columns));
            for (String line; (line = PlinkGlmInputs.line(input, 16384)) != null;) {
                String[] f = line.split("\t", -1);
                if (f.length != columns.size()) throw new IOException("Cohort row width differs from header");
                Integer i = index.remove(new PlinkGlmInputs.Id(f[0], f[1]));
                if (i == null) throw new IOException("Unknown or duplicate cohort FID/IID. Check the FAM pairs");
                String group = grouped ? f[3] : "all";
                if (group.equals("NA") || !group.matches("[A-Za-z0-9][A-Za-z0-9_.-]{0,63}"))
                    throw new IOException("Supply a nonmissing simple stratum for every sample");
                int start = grouped ? 4 : 3;
                double[] x = new double[f.length - start];
                for (int j = start; j < f.length; j++) x[j-start] = number(f[j], missing);
                double y = number(f[2], missing);
                if (!Double.isNaN(y) && !coding.equals("quantitative")) {
                    double control = coding.equals("0/1") ? 0 : 1;
                    if (y != control && y != control + 1) throw new IOException("Check --binary-coding");
                    y -= control;
                }
                ordered[i] = new Row(i, group, y, x);
            }
        }
        if (!index.isEmpty()) throw new IOException("Include every FAM pair once in the cohort");
        var result = new LinkedHashMap<String,List<Row>>();
        for (var row : ordered) {
            result.computeIfAbsent(row.group, k -> new ArrayList<>()).add(row);
            if (result.size() > 64) throw new IOException("Use at most 64 distinct strata");
        }
        return result;
    }

    static double number(String text, String missing) throws IOException {
        if (!text.equals("NA")) return PlinkGlmInputs.numeric(text);
        if (missing.equals("error")) throw new IOException("Resolve missing values or choose --missing exclude");
        return Double.NaN;
    }

    private static void scan(Path dir, PlinkBedDataset bed, Map<String,List<Row>> groups, int base,
            boolean adjusted, String model, boolean contrasts, List<String> warnings, Map<String,Object> manifest) throws Exception {
        int passed = 0, failed = 0, fallback = 0, excluded = 0;
        var panels = new ArrayList<Panel>();
        try (var counts = output(dir, "panels.tsv", "stratum", "panel", "covariate_terms", "total", "eligible", "excluded");
             var results = output(dir, "results.tsv", "stratum", "panel", "chr", "pos", "id", "a1", "a2", "n",
                     "a1_count", "cases", "controls", "fit", "beta", "se", "stat", "df", "p", "neg_log10_p");
             var issues = output(dir, "issues.tsv", "stratum", "panel", "id", "n", "reason")) {
            for (var entry : groups.entrySet()) {
                for (int add = 0; add <= (adjusted ? 1 : 0); add++) {
                    var p = PlinkContrasts.panel(entry.getKey(), entry.getValue(), base, add == 1);
                    var complete = p.complete();
                    panels.add(p);
                    int total = entry.getValue().size();
                    excluded += total - complete.size();
                    counts.printRecord(p.group, p.name, p.terms, total, complete.size(), total - complete.size());
                }
            }
            boolean binary = !model.equals("linear");
            if (contrasts) PlinkContrasts.audit(dir, bed.samples().size(), groups, panels, manifest, warnings);
            for (var v : bed.selectedVariants()) {
                if (!v.chromosome().matches("[1-9]|1[0-9]|2[0-2]") || !v.allele1().matches("[ACGT]{1,1000}")
                        || !v.allele2().matches("[ACGT]{1,1000}"))
                    throw new IOException("Use autosomes 1..22 and uppercase resolved DNA alleles at " + v.id());
                double[] dosage = bed.readAllele1Dosages(v);
                for (var p : panels) {
                    int n = 0, copies = 0, cases = 0;
                    for (Row r : p.complete) if (!Double.isNaN(dosage[r.index])) {
                        n++;
                        copies += (int) dosage[r.index];
                        if (binary && r.y == 1) cases++;
                    }
                    Estimate fit;
                    try {
                        if (n <= p.terms + 2) throw new IOException("INSUFFICIENT_DF");
                        if (binary && (cases == 0 || cases == n)) throw new IOException("ONE_CLASS");
                        fit = fit(p, base, dosage, n, model);
                    } catch (IOException invalid) {
                        issues.printRecord(p.group, p.name, v.id(), n, invalid.getMessage());
                        failed++;
                        continue;
                    }
                    if (fit.method.equals("firth-fallback")) fallback++;
                    results.printRecord(p.group, p.name, v.chromosome(), v.position(), v.id(), v.allele1(),
                            v.allele2(), n, copies, binary ? cases : "NA", binary ? n-cases : "NA",
                            fit.method, fit.beta, fit.se, fit.beta/fit.se, binary ? "NA" : n-p.terms-2,
                            Math.exp(fit.lp) > 0 ? Math.exp(fit.lp) : "NA", -fit.lp/Math.log(10));
                    passed++;
                }
            }
        }
        manifest.put("reportable", passed);
        manifest.put("unreportable", failed);
        manifest.put("fallback_fits", fallback);
        if (passed == 0) throw new IOException("No reportable association. Check complete cases, variation, "
                + "design rank and separation. For binary traits consider --model firth-fallback");
        if (failed > 0) warnings.add("WARNING. " + failed + " tests withheld. Review issues.tsv, genotype "
                + "variation, panel sizes, design rank and case counts before interpretation.");
        if (excluded > 0) warnings.add("WARNING. Review panels.tsv for missing data. Excluded " + excluded
                + " sample-panel pairs. Check results.tsv for additional per-variant genotype exclusions.");
        if (fallback > 0) warnings.add("WARNING. " + fallback
                + " logistic fits required Firth. Check fit in results.tsv and review sparse cells.");
    }

    record Estimate(String method, double beta, double se, double lp) {}

    static Estimate fit(Panel panel, int base, double[] dosage, int n, String model) throws IOException {
        double[] y = new double[n], g = new double[n];
        double[][] cov = new double[panel.terms][n];
        int i = 0;
        for (Row r : panel.complete) {
            if (Double.isNaN(dosage[r.index])) continue;
            y[i] = r.y;
            g[i] = dosage[r.index];
            for (int j = 0; j < base; j++) cov[j][i] = r.covariates[j];
            if (panel.terms > base) {
                double x = r.covariates[base];
                cov[base][i] = x;
                cov[base+1][i] = x*x;
                if (!Double.isFinite(x*x) || x != 0 && x*x == 0) throw new IOException("RESCALE_QUADRATIC_TERM");
            }
            i++;
        }
        var q = basis(cov, n);
        if (model.equals("linear")) return linear(y, g, q);
        // Partial out the nuisance span without rescaling g. The coefficient and
        // its SE stay on the original per-copy scale, also for penalized fits.
        remove(g, q);
        double gg = dot(g, g);
        if (!(gg > n * 1e-20)) throw new IOException("CONSTANT_OR_DEPENDENT_GENOTYPE");
        int k = q.size() + 1;
        double[][] x = q.toArray(new double[k][]);
        x[k-1] = g;
        if (!model.equals("firth")) {
            try {
                var mle = RegenieFirth.fit(y, x, new double[n], new double[k], k, false);
                double lowCase = Double.POSITIVE_INFINITY, highControl = Double.NEGATIVE_INFINITY;
                boolean varies = false;
                for (int j = 0; j < n; j++) {
                    double t = mle.eta()[j];
                    if (y[j] == 1) lowCase = Math.min(lowCase, t);
                    else highControl = Math.max(highControl, t);
                    varies |= t != mle.eta()[0];
                }
                if (varies && lowCase >= highControl) throw new IOException("SEPARATION");
                return estimate("logistic", mle.beta()[k-1], mle.lastSe(), 0);
            } catch (IOException failed) {
                if (!model.equals("firth-fallback")) throw new IOException("CHECK_LOGISTIC_FIT_OR_SEPARATION", failed);
            }
        }
        try {
            var firth = RegenieFirth.fit(y, x, new double[n], new double[k], k, true);
            return estimate(model, firth.beta()[k-1], firthSe(x, firth), 0);
        } catch (IOException failed) {
            throw new IOException("CHECK_FIRTH_FIT_OR_SCALE", failed);
        }
    }

    // PLINK 2 FirthComputeSecondWeightsD uses w*(1+h) for Wald inference.
    // Compute leverage from the ordinary information factor, then obtain
    // the last diagonal of the new inverse via weighted QR.
    private static double firthSe(double[][] x, RegenieFirth.Fit fit) throws IOException {
        int n = fit.weight().length;
        double[] scale = new double[n], row = new double[x.length];
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < x.length; j++) {
                double v = x[j][i];
                for (int k = 0; k < j; k++) v -= fit.lower()[j][k] * row[k];
                row[j] = v / fit.lower()[j][j];
            }
            double w = fit.weight()[i];
            scale[i] = Math.sqrt(w * (1 + w * dot(row, row)));
        }
        var orthogonal = new ArrayList<double[]>();
        double length = 0;
        for (double[] col : x) {
            double[] v = new double[n];
            for (int i = 0; i < n; i++) v[i] = col[i] * scale[i];
            RegenieQt.project(v, orthogonal);
            RegenieQt.project(v, orthogonal);
            length = Math.sqrt(dot(v, v));
            if (!(length > 0) || !Double.isFinite(length)) throw new IOException("UNSTABLE_INFORMATION");
            for (int i = 0; i < n; i++) v[i] /= length;
            orthogonal.add(v);
        }
        return 1 / length;
    }

    static List<double[]> basis(double[][] cov, int n) throws IOException {
        List<double[]> q;
        try { q = RegenieQt.basis(Arrays.asList(cov), n); }
        catch (IOException rank) { throw new IOException("CHECK_COVARIATE_RANK_OR_SCALE", rank); }
        return q;
    }

    // Both vectors are scratch space. Reusing a basis is valid only on the same rows.
    static Estimate linear(double[] y, double[] g, List<double[]> q) throws IOException {
        int n = y.length;
        // Partial out the nuisance span without rescaling g. The coefficient and
        // its SE stay on the original per-copy scale, also for penalized fits.
        remove(g, q);
        double gg = dot(g, g);
        if (!(gg > n * 1e-20)) throw new IOException("CONSTANT_OR_DEPENDENT_GENOTYPE");
        int k = q.size() + 1;
        double spread = 0;
        for (double value : y) spread = Math.max(spread, Math.abs(value - y[0]));
        remove(y, q);
        double b = dot(g, y) / gg;
        double total = dot(y, y);
        if (!(Math.sqrt(total) > 1e-12 * spread)) throw new IOException("TRAIT_IN_NUISANCE_SPAN");
        for (int j = 0; j < n; j++) y[j] -= b*g[j];
        double rss = dot(y, y);
        if (!(rss > total * 1e-24)) throw new IOException("NO_RESIDUAL_VARIANCE");
        return estimate("linear", b, Math.sqrt(rss / (n-k) / gg), n-k);
    }

    private static void remove(double[] v, List<double[]> q) {
        double origin = v[0];
        for (int j = 0; j < v.length; j++) v[j] -= origin;
        RegenieQt.project(v, q);
        RegenieQt.project(v, q);
    }

    static Estimate estimate(String fit, double beta, double se, int df) throws IOException {
        double z = Math.abs(beta/se);
        if (!(se > 0) || !Double.isFinite(se) || !Double.isFinite(z)) throw new IOException("UNSTABLE_FIT");
        double tail = df == 0 ? Normal.cumulative(z, 0, 1, false, true) : T.cumulative(z, df, false, true);
        double lp = Math.min(0, Math.log(2) + tail);
        if (!Double.isFinite(lp)) throw new IOException("INVALID_TAIL");
        return new Estimate(fit, beta, se, lp);
    }
}
