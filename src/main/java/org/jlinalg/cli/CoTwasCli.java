/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;

import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** R015. Test prepared, externally validated gene predictions as in coTWAS STEP13. */
final class CoTwasCli {
    private CoTwasCli() {}

    private static final String HELP = """
            cotwas --input PREDICTIONS.tsv --samples SITES.tsv [--models WEIGHTS.tsv] --out NEW
              [--min-sites 32]
            Use grouped rows with tissue gene site id C E M I in --input, dot for absent models.
            Supply network-averaged predictions already validated in independent data. C is CIS,
            E EpiXcan, M MODULE and I INGENE. Use one of C E I M CI CM EI EM MI CMI EMI per site.
            --samples starts with site id Dx Sex then optional C1 C2 ... eigenvariates.
            Code Dx as 1 control and 2 case. Sex has two levels per site. Use dot for unused PCs.
            --models has tissue gene model intercept C E M I. Supply trained coefficients
            for each multimodal combination used. See docs/cotwas.md for ordering and filters.
            SKIP3. Restore missing files. FAIL2. Correct invalid inputs or unstable models and retry.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("input", "samples", "models", "out", "min-sites"));
            return VariantScoreAnalysis.execute("cotwas", "association", opts, out, err,
                    (dir, manifest, warnings) -> analyze(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". Check cotwas --help.");
            return 2;
        }
    }

    private static final String[] INPUT = {"tissue", "gene", "site", "id", "C", "E", "M", "I"};
    private static final String[] MODELS = {"tissue", "gene", "model", "intercept", "C", "E", "M", "I"};
    private static final Set<String> MULTI = Set.of("CI", "CM", "EI", "EM", "MI", "CMI", "EMI");
    private record Gene(String tissue, String name) {}
    private record Model(Gene gene, String mode) {}
    private record Sample(double outcome, String sex, double[] pcs) {}
    private record Cohort(Map<String,Integer> index, CoTwasFit.Design design) {}
    private record Combination(double intercept, double[] coefficients) {}

    private static Gene gene(CSVRecord row) throws IOException {
        return new Gene(field(row, "tissue"), field(row, "gene"));
    }

    private static Map<String,Cohort> cohorts(Path path) throws IOException {
        Map<String,Map<String,Sample>> groups = new LinkedHashMap<>();
        try (var table = open(path, "site", "id", "Dx", "Sex")) {
            var header = table.getHeaderNames();
            if (!header.subList(0, 4).equals(List.of("site", "id", "Dx", "Sex"))
                    || header.stream().skip(4).anyMatch(h -> !h.matches("C[0-9].*")))
                throw new IOException("Start --samples with site id Dx Sex, then optional C1 C2 ...");
            for (var row : table) {
                String site = field(row, "site");
                double y = number(field(row, "Dx"), "Dx") - 1;
                if (y != 0 && y != 1) throw new IOException("Use Dx 1 for controls and 2 for cases");
                double[] pc = new double[header.size() - 4];
                for (int j = 0; j < pc.length; j++) {
                    String name = header.get(j + 4), value = field(row, name);
                    pc[j] = value.equals(".") ? Double.NaN : number(value, name);
                }
                var sample = new Sample(y, field(row, "Sex"), pc);
                if (groups.computeIfAbsent(site, key -> new LinkedHashMap<>())
                        .putIfAbsent(field(row, "id"), sample) != null)
                    throw new IOException("Duplicate sample ID within site " + site);
            }
        }
        Map<String,Cohort> result = new LinkedHashMap<>();
        for (var entry : groups.entrySet()) {
            String site = entry.getKey();
            var rows = entry.getValue();
            Map<String,Integer> index = new HashMap<>();
            Set<String> levels = new TreeSet<>();
            rows.values().forEach(s -> levels.add(s.sex));
            if (levels.size() != 2) throw new IOException("Supply exactly two Sex levels at " + site);
            String first = levels.iterator().next();
            int n = rows.size();
            double[] y = new double[n], sex = new double[n];
            var pcs = new double[rows.values().iterator().next().pcs.length][n];
            for (var e : rows.entrySet()) {
                int i = index.size();
                index.put(e.getKey(), i);
                Sample s = e.getValue();
                y[i] = s.outcome;
                sex[i] = s.sex.equals(first) ? 0 : 1;
                for (int j = 0; j < pcs.length; j++) pcs[j][i] = s.pcs[j];
            }
            List<double[]> x = new ArrayList<>();
            x.add(sex);
            for (double[] column : pcs) {
                long missing = Arrays.stream(column).filter(Double::isNaN).count();
                if (missing == 0) x.add(column);
                else if (missing != n) throw new IOException("Partially missing eigenvariate at site " + site);
            }
            try {
                result.put(site, new Cohort(index, new CoTwasFit.Design(y, x.toArray(double[][]::new))));
            } catch (IllegalArgumentException ex) {
                throw new IOException("Site " + site + ". " + ex.getMessage(), ex);
            }
        }
        if (result.isEmpty()) throw new IOException("Supply nonempty --samples");
        return result;
    }

    // The same available columns must be used for all samples at a gene and site.
    private static String readValues(CSVRecord row, double[] values) throws IOException {
        StringBuilder mode = new StringBuilder();
        for (int j = 0; j < values.length; j++) {
            String name = INPUT[4 + j], field = field(row, name);
            if (field.equals(".")) values[j] = 0;
            else {
                values[j] = number(field, name);
                mode.append(name);
            }
        }
        return mode.toString();
    }

    private static Map<Model,Combination> combinations(Path path) throws IOException {
        Map<Model,Combination> result = new HashMap<>();
        try (var table = open(path, MODELS)) {
            if (table.getHeaderNames().size() != MODELS.length) throw new IOException("Unexpected --models columns");
            for (var row : table) {
                double[] coef = new double[4];
                String mode = readValues(row, coef);
                if (!MULTI.contains(mode) || !mode.equals(field(row, "model")))
                    throw new IOException("Match --models coefficients to the exact multimodal code and use dots elsewhere");
                var model = new Model(gene(row), mode);
                var weights = new Combination(number(field(row, "intercept"), "intercept"), coef);
                if (result.putIfAbsent(model, weights) != null) throw new IOException("Duplicate weights for " + model);
            }
        }
        return result;
    }

    private static final class Block {
        final Gene gene;
        final String site;
        final Cohort cohort;
        final String mode;
        final Combination weights;
        final double[] predictions;
        final BitSet seen = new BitSet();

        Block(Gene gene, String site, Cohort cohort, String mode, Map<Model,Combination> models) throws IOException {
            if (cohort == null) throw new IOException("Unknown prediction site " + site);
            if (mode.length() != 1 && !MULTI.contains(mode))
                throw new IOException("Select a supported prediction combination at " + gene + " in " + site);
            this.gene = gene;
            this.site = site;
            this.cohort = cohort;
            this.mode = mode;
            this.predictions = new double[cohort.index.size()];
            if (mode.length() > 1 && models == null)
                throw new VariantScoreAnalysis.Unavailable("Supply --models with independent multimodal weights");
            weights = mode.length() == 1 ? null : models.get(new Model(gene, mode));
            if (mode.length() > 1 && weights == null)
                throw new IOException("Missing trained --models coefficients for " + gene + " and " + mode);
        }

        void add(String id, String available, double[] x) throws IOException {
            Integer index = cohort.index.get(id);
            if (index == null || seen.get(index)) throw new IOException("Unknown or duplicate ID at " + site + " " + gene);
            if (!available.equals(mode)) throw new IOException("Inconsistent modalities at " + site + " " + gene);
            seen.set(index);
            double value = weights == null ? 0 : weights.intercept;
            for (int j = 0; j < x.length; j++) value += x[j] * (weights == null ? 1 : weights.coefficients[j]);
            predictions[index] = value;
        }

        CoTwasFit.Site fit() throws IOException {
            if (seen.cardinality() != predictions.length)
                throw new IOException("Match all sample IDs for " + site + " " + gene);
            try {
                return cohort.design.fit(predictions);
            } catch (IllegalArgumentException ex) {
                throw new IOException(site + " " + gene + ". " + ex.getMessage(), ex);
            }
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        int minSites = FollowupSupport.integer(opts, "min-sites", 32, 2, Integer.MAX_VALUE);
        Pin predictions = input(opts, "input"), samples = input(opts, "samples");
        Pin weights = opts.containsKey("models") ? input(opts, "models") : null;
        var panels = cohorts(samples.path());
        var models = weights == null ? null : combinations(weights.path());
        var genes = new HashSet<Gene>();
        Set<String> usedSites = new HashSet<>();
        List<CoTwasFit.Site> fits = new ArrayList<>();
        Set<String> sites = new HashSet<>();
        Counts totals = new Counts();
        try (var table = open(predictions.path(), INPUT);
             var perSite = output(dir, "sites.tsv", "tissue", "gene", "site", "model", "n", "df",
                     "linear_beta", "linear_se", "linear_p", "beta", "se", "wald_p", "lrt", "lrt_p", "pseudo_r2");
             var meta = output(dir, "meta.tsv", "tissue", "gene", "sites", "n", "stouffer_sites", "stouffer_p",
                     "beta", "se", "wald_p", "tau2", "q", "q_p", "linear_fisher_z", "linear_se", "linear_p",
                     "linear_tau2", "linear_q", "linear_q_p", "screen")) {
            if (table.getHeaderNames().size() != INPUT.length) throw new IOException("Unexpected --input columns");
            Block block = null;
            double[] values = new double[4];
            for (var row : table) {
                Gene target = gene(row);
                String site = field(row, "site");
                String mode = readValues(row, values);
                if (block == null || !block.gene.equals(target) || !site.equals(block.site)) {
                    if (block != null) finishSite(block, perSite, fits);
                    if (block == null || !block.gene.equals(target)) {
                        if (block != null) totals.summarize(block.gene, minSites, fits, meta);
                        sites.clear();
                        fits.clear();
                        if (!genes.add(target)) throw new IOException("Group all rows for " + target);
                    }
                    if (!sites.add(site)) throw new IOException("Group rows by site within " + target);
                    usedSites.add(site);
                    block = new Block(target, site, panels.get(site), mode, models);
                }
                block.add(field(row, "id"), mode, values);
            }
            if (block == null) throw new IOException("Supply nonempty --input");
            finishSite(block, perSite, fits);
            totals.summarize(block.gene, minSites, fits, meta);
        }
        predictions.check();
        samples.check();
        if (weights != null) weights.check();
        manifest.put("predictions_sha256", predictions.sha256());
        manifest.put("samples_sha256", samples.sha256());
        if (weights != null) manifest.put("models_sha256", weights.sha256());
        manifest.put("min_sites", minSites);
        manifest.put("genes_by_tissue", genes.size());
        manifest.put("screen_pass", totals.passed);
        manifest.put("upstream", "fabiana1rossi/coTWAS@088fed14499626694aec303f6924164674c54a3a STEP13");
        if (usedSites.size() < panels.size()) warnings.add("Some sites lack all predictions. Check --input coverage.");
        if (totals.omitted > 0) warnings.add("Stouffer omitted " + totals.omitted
                + " LRT p-values of 0 or 1. Check sites.tsv and stouffer_sites before interpreting the test.");
        if (totals.passed < genes.size()) warnings.add((genes.size() - totals.passed)
                + " tissue-gene pairs excluded by the screen. Review site counts, heterogeneity and LRT p-values in meta.tsv.");
    }

    private static void finishSite(Block b, VariantScoreAnalysis.TableWriter perSite, List<CoTwasFit.Site> fits)
            throws IOException {
        var fit = b.fit();
        fits.add(fit);
        perSite.printRecord(b.gene.tissue, b.gene.name, b.site, b.mode, fit.n(), fit.residualDf(),
                fit.linearBeta(), fit.linearSe(), fit.linearP(), fit.beta(), fit.se(), fit.waldP(),
                fit.lrt(), fit.lrtP(), fit.pseudoR2());
    }

    private static final class Counts {
        int omitted, passed;

        void summarize(Gene gene, int minSites, List<CoTwasFit.Site> fits, VariantScoreAnalysis.TableWriter meta)
                throws IOException {
            var result = CoTwasMeta.combine(fits);
            var logistic = result.logistic();
            var linear = result.linear();
            omitted += fits.size() - result.validP();
            String screen = fits.size() < minSites ? "TOO_FEW_SITES" : logistic.qP() <= 0.001 ? "HETEROGENEOUS"
                    : result.stoufferP() == null ? "NO_STOUFFER" : "PASS";
            if (screen.equals("PASS")) passed++;
            long n = fits.stream().mapToLong(CoTwasFit.Site::n).sum();
            meta.printRecord(gene.tissue, gene.name, fits.size(), n, result.validP(),
                    result.stoufferP() == null ? "NA" : result.stoufferP(),
                    logistic == null ? "NA" : logistic.beta(), logistic == null ? "NA" : logistic.se(),
                    logistic == null ? "NA" : logistic.p(), logistic == null ? "NA" : logistic.tau2(),
                    logistic == null ? "NA" : logistic.q(), logistic == null ? "NA" : logistic.qP(),
                    linear == null ? "NA" : linear.beta(), linear == null ? "NA" : linear.se(),
                    linear == null ? "NA" : linear.p(), linear == null ? "NA" : linear.tau2(),
                    linear == null ? "NA" : linear.q(), linear == null ? "NA" : linear.qP(), screen);
        }
    }
}
