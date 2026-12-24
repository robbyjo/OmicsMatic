/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.*;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.*;
import static org.jlinalg.cli.RemetaScoreInputs.*;

/** Multi-cohort QT score tests, with one pooled covariance matrix at a time. */
final class RemetaScores {
    private static final String HELP = """
            remeta score --studies TSV --trait Y --set-list SETS --anno-file ANNO --mask-def MASKS --out NEW
              Quantitative HTPv4. Studies TSV columns cohort, htp, ld. Paths relative to that TSV.
              Use REMETA ld-deflate text blocks in set-list order with 0-based signed correlations.
              [--genep-def GROUPS] [--af-strategy overall|max] [--cutoff-rule le|lt] [--merge-precision htp|full]
              [--burden-aaf-bins 0.0001,0.001,0.005,0.01] [--burden-singleton-def across|within|omit]
              [--burden-weight-strategy uniform|beta] [--skato-weight-strategy beta|uniform]
              [--skato-max-aaf 0.01] [--skato-min-aac 1] [--acatv-weight-strategy beta|uniform]
              [--acatv-max-aaf 0.01] [--acatv-min-aac 5]
              [--condition-map FILE] rows GENE ID1,ID2 with conditioning scores and LD in every study.
              Check WARNINGS.md, scores.tsv, pooled.tsv, membership.tsv and excluded.tsv first.
              Mask tests in results.tsv, rho diagnostics in rho.tsv, family tests and GENE_P in gene.tsv.
              SKIP3 restore missing inputs. FAIL2 fix mismatched or invalid data and retry in a new directory.
              See docs/literature/remeta-score.md for assumptions and original v0.9.0 comparisons.
            """;
    private static final Set<String> OPTIONS = Set.of("studies","trait","set-list","anno-file","mask-def","out",
            "genep-def","af-strategy","cutoff-rule","merge-precision","burden-aaf-bins","burden-singleton-def",
            "burden-weight-strategy","skato-weight-strategy","acatv-weight-strategy",
            "skato-max-aaf","acatv-max-aaf","skato-min-aac","acatv-min-aac","condition-map");

    static int run(List<String> args, PrintStream out, PrintStream err) {
        if (args.isEmpty() || args.contains("-h") || args.contains("--help")) {
            out.print(HELP);
            return 0;
        }
        var o = options(args.toArray(String[]::new), OPTIONS);
        return VariantScoreAnalysis.execute("remeta", "score", o, out, err,
                (dir, manifest, warnings) -> new RemetaScores(o).analyze(o, dir, manifest, warnings));
    }

    private record Bin(String family, double freq, int min, boolean beta) {
        String label() { return freq < 0 ? "singleton" : BigDecimal.valueOf(freq).stripTrailingZeros().toPlainString(); }
    }
    private record Result(String mask, String test, double log) {}
    private record Reports(TableWriter results, TableWriter membership, TableWriter excluded, TableWriter rho) {}

    private final List<Bin> bins = new ArrayList<>();
    private final String singleton;
    private final boolean maximum, strict, rounded;
    private int tested, failed, empty, partial, groups, incompleteGrid;

    private static String choice(Map<String,String> o, String key, String... choices) {
        String value = o.getOrDefault(key, choices[0]);
        if (!List.of(choices).contains(value)) throw new IllegalArgumentException("Choose --" + key + " from " + List.of(choices));
        return value;
    }

    private static double fraction(String token) {
        double cutoff = finite(token, "AAF");
        if (!(cutoff > 0 && cutoff <= 1)) throw new IllegalArgumentException("Use AAF cutoffs in (0,1]");
        return cutoff;
    }

    private RemetaScores(Map<String,String> o) {
        rounded = choice(o, "merge-precision", "htp", "full").equals("htp");
        maximum = choice(o, "af-strategy", "overall", "max").equals("max");
        strict = choice(o, "cutoff-rule", "le", "lt").equals("lt");
        singleton = choice(o, "burden-singleton-def", "across", "within", "omit");
        boolean beta = choice(o, "burden-weight-strategy", "uniform", "beta").equals("beta");
        if (!singleton.equals("omit")) bins.add(new Bin("BURDEN", -1, 0, beta));
        var seen = new HashSet<Double>();
        for (String name : o.getOrDefault("burden-aaf-bins", "0.0001,0.001,0.005,0.01").split(",", -1)) {
            double value = fraction(name);
            if (!seen.add(value)) throw new IllegalArgumentException("Duplicate burden AAF bin " + name);
            bins.add(new Bin("BURDEN", value, 0, beta));
        }
        for (String key : List.of("skato", "acatv"))
            bins.add(new Bin(key.equals("skato") ? "SKATO-ACAT" : "ACATV", fraction(o.getOrDefault(key+"-max-aaf","0.01")),
                    integer(o, key+"-min-aac", key.equals("skato") ? 1 : 5, 0, Integer.MAX_VALUE),
                    choice(o, key+"-weight-strategy", "beta", "uniform").equals("beta")));
    }

    private void analyze(Map<String,String> o, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        String trait = required(o, "trait");
        manifest.put("reference", "REMETA 0.9.0 quantitative score tests");
        manifest.put("comparison", strict ? "LT" : "LE");
        manifest.put("singleton", singleton);
        manifest.put("merge_precision", rounded ? "htp" : "full");
        manifest.put("frequency", maximum ? "max" : "overall");
        manifest.put("tests", bins.stream().map(b -> Map.of("test",b.family,"bin",b.label(),
                "min_aac",b.min,"weight",b.beta ? "beta" : "uniform")).toList());
        try (var data = new RemetaScoreInputs(trait, warnings);
             var audit = output(dir, "scores.tsv", "cohort","id","alleles","n","aac","aaf","reported_score","score","variance","status");
             var pooled = output(dir, "pooled.tsv", "gene","id","category","cohorts","aac","an","overall_aaf","max_aaf",
                     "score","variance","singleton","conditioned_on");
             var members = output(dir, "membership.tsv", "gene","mask","bin","test","id","weight");
             var results = output(dir, "results.tsv", "gene","mask","bin","test","n","p","log10p","score","variance","chisq","merge_log10p");
             var excluded = output(dir, "excluded.tsv", "gene","mask","bin","test","reason");
             var rho = output(dir, "rho.tsv", "gene","mask","bin","rho","effective_rho","q","rank","method","log10p");
             var omnibus = output(dir, "gene.tsv", "gene","trait","group","test","n","p","log10p")) {
            data.read(o, audit);
            var reports = new Reports(results, members, excluded, rho);
            for (Gene gene : data.genes) {
                Data a = data.pool(gene);
                var ids = List.copyOf(gene.annotations().keySet());
                String adjust = gene.adjust().isEmpty() ? "NA" : String.join(",", gene.adjust());
                for (int j = 0; j < ids.size(); j++) {
                    String id = ids.get(j);
                    if (a.counts()[j] == 0) {
                        excluded.printRecord(gene.name(), "NA", "NA", id, "NO_VALID_COHORT");
                        continue;
                    }
                    pooled.printRecord(gene.name(), id, gene.annotations().get(id), a.counts()[j], a.aac()[j],
                            a.an()[j], a.aac()[j]/a.an()[j], a.max()[j], a.u()[j], a.v()[j][j], singleton(a, j), adjust);
                }
                var scores = new ArrayList<Result>();
                for (var mask : data.masks.entrySet()) for (var bin : bins)
                    test(gene, ids, a, mask.getKey(), mask.getValue(), bin, reports, scores);
                combine(gene, trait, data.groups, scores, omnibus, excluded);
            }
            data.finish(manifest);
        }
        manifest.put("mask_tests", tested);
        manifest.put("numerical_failures", failed);
        manifest.put("empty_masks", empty);
        manifest.put("partial_rho_grids", incompleteGrid);
        manifest.put("gene_p_tests", groups);
        manifest.put("incomplete_groups", partial);
        if (groups == 0) throw new IOException("No GENE_P group could be computed. Check mask definitions, counts, LD and score variances");
        if (failed + partial + empty + incompleteGrid > 0)
            warnings.add("CHECK COVERAGE. " + empty + " empty tests, " + failed + " numerical failures, " + incompleteGrid
                    + " incomplete rho grids and " + partial + " groups with fewer than three families. "
                    + "Check excluded.tsv, rho.tsv, membership.tsv and the n column of gene.tsv before using results.");
        if (strict) warnings.add("STRICT CUTOFF. Equality is excluded. REMETA 0.9.0 normally includes equality.");
        if (o.containsKey("condition-map")) warnings.add("CONDITIONAL SCORES. Check the conditioning IDs in pooled.tsv and "
                + "confirm the same variants and LD reference in every cohort.");
        warnings.add("VERIFY INPUTS. Use independent cohorts with matching trait units, assembly, allele orientation and LD order. "
                + "Missing off-diagonal LD pairs mean zero correlation. Check LD sparsity. Results are quantitative score tests.");
    }

    private boolean singleton(Data a, int j) {
        return singleton.equals("within") ? a.within()[j] : singleton.equals("across") && a.aac()[j] == 1;
    }

    private void test(Gene gene, List<String> ids, Data a, String mask, Set<String> categories, Bin bin,
                      Reports report, List<Result> results) throws IOException {
        var indices = new ArrayList<Integer>();
        double broadest = bins.stream().mapToDouble(Bin::freq).max().orElseThrow();
        for (int j = 0; j < ids.size(); j++) {
            if (!categories.contains(gene.annotations().get(ids.get(j))) || a.counts()[j] == 0 || a.aac()[j] < bin.min)
                continue;
            double f = maximum ? a.max()[j] : a.aac()[j]/a.an()[j];
            // Upstream filters an entire gene at the broadest cutoff, then selects each bin.
            if (strict ? f >= broadest : f > broadest) continue;
            if (bin.freq < 0 ? !singleton(a,j) : strict ? f >= bin.freq : f > bin.freq) continue;
            indices.add(j);
        }
        int n = indices.size();
        String key = gene.name(), label = bin.label();
        if (n == 0) {
            report.excluded.printRecord(key, mask, label, bin.family, "NO_ELIGIBLE_VARIANTS");
            empty++;
            return;
        }
        double[] u = new double[n], w = new double[n], v = new double[n];
        boolean acatv = bin.family.equals("ACATV");
        double[][] cov = acatv ? null : new double[n][n];
        for (int i = 0; i < n; i++) {
            int j = indices.get(i);
            double f = a.aac()[j]/a.an()[j];
            double maf = Math.min(f, 1-f);
            double beta = 25 * Math.pow(1-maf, 24);
            w[i] = !bin.beta ? 1 : acatv ? beta*beta*maf*(1-maf) : beta;
            u[i] = a.u()[j];
            v[i] = a.v()[j][j];
            if (!acatv) for (int k = 0; k < n; k++) cov[i][k] = a.v()[j][indices.get(k)];
            report.membership.printRecord(key, mask, label, bin.family, ids.get(j), w[i]);
        }
        try {
            double log;
            RemetaScoreTests.Burden burden = null;
            if (bin.family.equals("BURDEN")) {
                burden = RemetaScoreTests.wst(u, cov, w);
                log = burden.logP();
            } else if (acatv) {
                log = RemetaScoreTests.acatv(u, v, w);
            } else {
                var skato = RemetaScoreTests.skato(u, cov, w);
                log = skato.logP();
                if (skato.grid().size() != 8) incompleteGrid++;
                for (var r : skato.grid()) {
                    report.rho.printRecord(key, mask, label, r.rho(), r.effectiveRho(), r.q(), r.rank(), r.method(), r.logP());
                    if (r.rho() == 0) {
                        report.results.printRecord(key, mask, label, "SKAT", n, RemetaAcat.probability(r.logP()),
                                r.logP(), "NA", "NA", "NA", "NA");
                        tested++;
                    }
                }
            }
            double mergeLog = rounded ? htpLog(log) : log;
            report.results.printRecord(key, mask, label, bin.family, n, RemetaAcat.probability(log), log,
                    burden == null ? "NA" : burden.score(), burden == null ? "NA" : burden.variance(),
                    burden == null ? "NA" : burden.chisq(), mergeLog);
            results.add(new Result(mask, bin.family, mergeLog));
            tested++;
        } catch (ArithmeticException ex) {
            failed++;
            report.excluded.printRecord(key, mask, label, bin.family, "NUMERICAL_FAILURE " + ex.getMessage());
        }
    }

    // The original gene command prints Pval using %g before merge reads it.
    // Below DBL_MIN it uses LOG10P printed with six digits after the decimal.
    static double htpLog(double log) {
        double p = Math.pow(10, -log);
        if (p <= Double.MIN_NORMAL) return new BigDecimal(log).setScale(6, RoundingMode.HALF_EVEN).doubleValue();
        double printed = new BigDecimal(p).round(new MathContext(6, RoundingMode.HALF_EVEN)).doubleValue();
        return printed == 1 ? 0 : -Math.log10(printed);
    }

    private void combine(Gene gene, String trait, Map<String,Set<String>> definitions, List<Result> scores,
                         TableWriter out, TableWriter excluded) throws IOException {
        for (var entry : definitions.entrySet()) {
            var components = new ArrayList<Double>();
            for (String family : List.of("ACATV", "BURDEN", "SKATO-ACAT")) {
                var logs = scores.stream().filter(r -> entry.getValue().contains(r.mask) && r.test.equals(family))
                        .map(Result::log).toList();
                if (logs.isEmpty()) {
                    excluded.printRecord(gene.name(), entry.getKey(), "NA", family, "ABSENT_FAMILY");
                    continue;
                }
                double log = RemetaAcat.combine(logs);
                components.add(log);
                String name = family.equals("SKATO-ACAT") ? family : family + "-ACAT";
                out.printRecord(gene.name(), trait, entry.getKey(), name, logs.size(), RemetaAcat.probability(log), log);
            }
            if (components.size() < 3) partial++;
            if (!components.isEmpty()) {
                double log = RemetaAcat.combine(components);
                out.printRecord(gene.name(), trait, entry.getKey(), "GENE_P", components.size(), RemetaAcat.probability(log), log);
                groups++;
            }
        }
    }
}
