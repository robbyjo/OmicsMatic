/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.GamlssFit.Result;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

final class GamlssCli {
    private GamlssCli() {}

    private static final String HELP = """
            gamlss nbi --input data.tsv --response count --group group --log-predictors days --out NEW
            gamlss poisson --input data.tsv --response count --group group --log-predictors days --out NEW
            gamlss logno-rc --input data.tsv --response time --event event --group group --sigma-group true --out NEW
              Native linear RS fits. Optional --id ID, --predictors X,Y, --log-predictors T,
              --group G, --reference LEVEL and --refit-all true. Every design includes an intercept.
              For nbi and logno-rc use --sigma-predictors A,B or --sigma-group true to model log scale.
              Use complete observations. Time must be positive. Event 1 means observed, 0 right censored.
              Log predictors have estimated slopes. Review WARNINGS.md, fit.tsv and coefficients.tsv.
              SKIP3 restore missing data or supply informative observations. FAIL2 check data, model
              and convergence before retrying in a new directory. See docs/literature/gamlss.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String family = args[0];
            if (!Set.of("nbi", "poisson", "logno-rc").contains(family))
                throw new IllegalArgumentException("Choose nbi, poisson or logno-rc");
            var allowed = new HashSet<>(Set.of("input", "response", "out", "predictors", "log-predictors",
                    "group", "reference", "refit-all", "id"));
            if (!family.equals("poisson")) Collections.addAll(allowed, "sigma-group", "sigma-predictors");
            if (family.equals("logno-rc")) allowed.add("event");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            return execute("gamlss", family, opts, out, err, (dir, meta, warnings) -> {
                if (!opts.containsKey("input")) throw new Unavailable("Supply --input");
                var pin = AnalysisFileSupport.input(opts, "input");
                var data = GamlssData.read(pin.path(), family, opts);
                meta.put("input_sha256", pin.sha256());
                meta.put("reference", data.baseline());
                meta.put("family", family);
                meta.put("algorithm", "RS");
                analyze(dir, family, data, warnings);
                pin.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See gamlss --help.");
            return 2;
        }
    }

    private static void analyze(Path dir, String family, GamlssData data, List<String> warnings) throws IOException {
        List<String> levels = new ArrayList<>();
        levels.add(data.baseline());
        if (data.all()) for (String level : data.groups()) if (!level.equals(data.baseline())) levels.add(level);
        int n = data.rows().size();
        if (data.all()) warnings.add("Reference-level refits report unadjusted, two-sided tests."
                + " Reciprocal comparisons reuse the same observations. Check multiplicity before interpretation.");
        String[] headings = {"reference", "parameter", "index", "term", "estimate", "std_error", "statistic", "p_value", "df"};
        String[] obs = {"reference", "index", "id", "group", "response", "event", "mu", "sigma", "median", "survival"};
        try (var fits = output(dir, "fit.tsv", "model", "reference", "n", "df", "df_fit", "deviance", "logLik",
                     "aic", "bic", "iterations", "converged", "covariance", "poisson_boundary");
             var coef = output(dir, "coefficients.tsv", headings);
             var refs = data.all() ? output(dir, "refits.tsv", headings) : null;
             var predictions = output(dir, "observations.tsv", obs);
             var all = data.all() ? output(dir, "refitted-observations.tsv", obs) : null;
             var trace = output(dir, "iterations.tsv", "reference", "cycle", "deviance", "mu_steps", "sigma_steps");
             var cov = output(dir, "covariance.tsv", "row", "column", "covariance")) {
            for (String level : levels) {
                Result f = new GamlssFit(data, family, level).fit();
                boolean primary = level.equals(data.baseline());
                int p = f.beta().length;
                fits.printRecord(family, level, n, n - p, p, f.deviance(), -0.5 * f.deviance(),
                        f.deviance() + 2 * p, f.deviance() + Math.log(n) * p, f.history().size(),
                        true, f.qr() ? "qr" : "hessian", f.boundary());
                for (var step : f.history())
                    trace.printRecord(level, step.cycle(), step.deviance(), step.locationSteps(), step.scaleSteps());
                if (f.boundary()) warnings.add("WARNING. NBI dispersion fell below 0.0001 for reference "
                        + level + ". The density uses the Poisson limit. Dispersion inference is unavailable."
                        + " Compare an explicit gamlss poisson fit.");
                if (f.qr()) warnings.add("WARNING. Joint covariance unavailable for reference " + level
                        + ". Using weighted QR by parameter with separate test degrees of freedom.");
                estimates(f, level, primary ? coef : null, refs, primary ? cov : null);
                for (int i = 0; i < n; i++) {
                    var row = data.rows().get(i);
                    boolean time = family.equals("logno-rc");
                    double mu = f.mu()[i], sigma = f.sigma()[i];
                    double median = time ? Math.exp(mu) : 0;
                    if (!Double.isFinite(median)) throw new IOException("Median overflow. Check scales");
                    Object[] record = {level, i + 1, row.id(), row.group(), row.y(), time ? (row.event() ? 1 : 0) : "NA",
                            mu, f.z() == null ? "NA" : sigma, time ? median : "NA",
                            time ? jdistlib.Normal.cumulative(Math.log(row.y()), mu, sigma, false, false) : "NA"};
                    if (primary) predictions.printRecord(record);
                    if (all != null) all.printRecord(record);
                }
            }
        }
    }

    private static void estimates(Result f, String level, TableWriter main, TableWriter refs, TableWriter cov)
            throws IOException {
        int p = f.x().terms().size(), n = f.mu().length;
        for (int i = 0; i < f.beta().length; i++) {
            boolean scale = i >= p;
            var terms = scale ? f.z().terms() : f.x().terms();
            int j = scale ? i - p : i;
            boolean unavailable = scale && f.boundary();
            double se = Math.sqrt(f.variance().getEntry(i, i));
            double stat = f.beta()[i] / se;
            int df = n - (f.qr() ? terms.size() : f.beta().length);
            boolean normal = f.qr() && f.z() == null;
            double prob = 2 * (normal ? jdistlib.Normal.cumulative(-Math.abs(stat), 0, 1, true, false)
                    : jdistlib.T.cumulative(-Math.abs(stat), df, true, false));
            if (!unavailable && (!Double.isFinite(stat) || !Double.isFinite(prob)))
                throw new IOException("Nonfinite test statistic. Check model identification");
            Object[] record = {level, scale ? "sigma" : "mu", j + 1, terms.get(j), f.beta()[i],
                    unavailable ? "NA" : se, unavailable ? "NA" : stat, unavailable ? "NA" : prob,
                    unavailable || normal ? "NA" : df};
            if (main != null) main.printRecord(record);
            if (refs != null) refs.printRecord(record);
            if (cov != null) for (int k = 0; k < f.beta().length; k++) {
                boolean missing = unavailable || (f.boundary() && k >= p) || (f.qr() && scale != (k >= p));
                cov.printRecord(i + 1, k + 1, missing ? "NA" : f.variance().getEntry(i, k));
            }
        }
    }
}
