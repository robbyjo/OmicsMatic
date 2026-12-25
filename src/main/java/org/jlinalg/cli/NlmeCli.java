/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.input;
import static org.jlinalg.cli.FollowupSupport.options;
import static org.jlinalg.cli.NlmeModel.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class NlmeCli {
    private NlmeCli() {}
    private static final String HELP = """
            nlme --input observations.tsv --out NEW [--method reml|ml]
              [--profile design --random intercept|slope|both --reduced intercept,day]
              [--profile fig2f|fig3g|fig4a]
              Fit one-level Gaussian mixed models in Java. Use a TSV with subject, time, response
              and one or more numeric fixed columns. Include your own constant for an intercept.
              Time enters a random slope only when requested. Repeated times and singletons are kept.
              A nested comparison always refits by ML. Review fit.tsv, fixed.tsv and observations.tsv.
              The P155 profiles use the released mouse data layouts. They omit lag selection and
              iterative bootstrap. See docs/literature/longitudinal.md for inputs and limitations.
              SKIP3 missing input or unidentifiable variance. FAIL2 malformed data or rank deficiency.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, Set.of("input", "random", "method", "reduced", "profile", "out"));
            return VariantScoreAnalysis.execute("nlme", "lme", opts, out, err,
                    (dir, meta, warnings) -> analyze(opts, dir, meta, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See nlme --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws IOException {
        boolean reml = switch (opts.getOrDefault("method", "reml").toLowerCase(Locale.ROOT)) {
            case "reml" -> true;
            case "ml" -> false;
            default -> throw new IOException("Choose --method reml or ml");
        };
        if (!opts.containsKey("input")) throw new VariantScoreAnalysis.Unavailable("Supply --input");
        var pin = input(opts, "input");
        var data = NlmeTable.read(pin.path(), opts);
        String reduced = data.name().equals("Fig2f") ? "intercept,day" : opts.get("reduced");
        var subset = reduced == null ? null : data.reduced(reduced);
        meta.put("input_sha256", pin.sha256());
        meta.put("profile", data.name());
        meta.put("random", data.random().name());
        meta.put("method", reml ? "REML" : "ML");
        meta.put("fixed_terms", data.terms());
        if (!data.name().equals("design")) warnings.add("WARNING. P155 released mouse script " + data.name()
                + ". Check the paper's different figure labels. Lag selection and iterative bootstrap were not run."
                + " Keep inference on the transformed response scale. See docs/literature/longitudinal.md.");
        if (data.name().equals("Fig3g")) warnings.add("Use the supplied x1 to x5 columns from the deposited design."
                + " Check their time origin and knots. The fit uses random slopes on the unshifted day.");
        Fit full = fit(data, reml, warnings);
        if (!reml) warnings.add("ML fixed.tsv uses the nlme summary adjustment to standard errors."
                + " Use covariance.tsv for the unadjusted model covariance.");
        summary(dir, data, full, reml);
        estimates(dir, data, full, reml, warnings);
        data.contrasts(dir);
        if (subset != null) {
            var fullMl = reml ? fit(data, false, warnings) : full;
            var reducedMl = fit(subset, false, warnings);
            double statistic = 2 * (fullMl.logLik() - reducedMl.logLik());
            if (statistic < -1e-7) throw new IOException("The full ML fit is worse than the reduced fit. Check convergence");
            statistic = Math.max(0, statistic);
            int df = fullMl.parameters() - reducedMl.parameters();
            try (var lrt = output(dir, "lrt.tsv", "reduced", "full", "df", "statistic", "p_value");
                 var models = output(dir, "comparison.tsv", "model", "method", "df", "logLik")) {
                lrt.printRecord(subset.name(), data.name(), df, statistic,
                        jdistlib.ChiSquare.cumulative(statistic, df, false, false));
                models.printRecord(subset.name(), "ML", reducedMl.parameters(), reducedMl.logLik());
                models.printRecord(data.name(), "ML", fullMl.parameters(), fullMl.logLik());
            }
            meta.put("reduced_terms", subset.terms());
            if (reml) warnings.add("The likelihood ratio uses separate ML refits in comparison.tsv."
                    + " Keep the REML estimates in fit.tsv separate.");
        }
        pin.check();
    }

    private static Fit fit(NlmeTable data, boolean reml, List<String> warnings) throws IOException {
        var fit = new NlmeModel(data.rows(), data.random(), reml).fit();
        if (fit.boundary()) warnings.add("WARNING. " + data.name() + (reml ? " REML" : " ML")
                + " covariance is near a boundary. Check the variance estimates and try a simpler random structure.");
        return fit;
    }

    private static void summary(Path dir, NlmeTable data, Fit f, boolean reml) throws IOException {
        int n = data.rows().size();
        int effective = reml ? n - data.terms().size() : n;
        try (var fit = output(dir, "fit.tsv", "model", "method", "n", "subjects", "df", "logLik", "AIC", "BIC", "sigma")) {
            fit.printRecord(data.name(), reml ? "REML" : "ML", n, f.effects().size(), f.parameters(), f.logLik(),
                    2 * (f.parameters() - f.logLik()), Math.log(effective) * f.parameters() - 2 * f.logLik(), f.sigma());
        }
    }

    private static double finite(double v) throws IOException {
        if (!Double.isFinite(v)) throw new IOException("Numeric overflow. Rescale response, time and fixed terms");
        return v;
    }

    private static void estimates(Path dir, NlmeTable data, Fit f, boolean reml, List<String> warnings) throws IOException {
        int n = data.rows().size(), p = data.terms().size();
        double adjust = reml ? 1 : Math.sqrt((double) n / (n - p));
        try (var fixed = output(dir, "fixed.tsv", "term", "estimate", "std_error", "df", "statistic", "p_value");
             var coef = output(dir, "coefficients.tsv", "term", "estimate");
             var cov = output(dir, "covariance.tsv", "row", "column", "covariance")) {
            for (int j = 0; j < p; j++) {
                String term = data.terms().get(j);
                double se = finite(Math.sqrt(f.covariance()[j][j]) * adjust);
                double statistic = finite(f.beta()[j] / se);
                int df = f.degrees()[j];
                if (df <= 0) warnings.add("WARNING. No denominator degrees of freedom for " + term
                        + ". Omit its test or supply more data.");
                fixed.printRecord(term, f.beta()[j], se, df, statistic,
                        df <= 0 ? "NA" : 2 * jdistlib.T.cumulative(-Math.abs(statistic), df, true, false));
                coef.printRecord(term, f.beta()[j]);
                for (int k = 0; k < p; k++)
                    cov.printRecord(data.terms().get(k), term, finite(f.covariance()[k][j]));
            }
        }
        String[] names = {"intercept", "day"};
        int start = data.random() == RandomEffect.SLOPE ? 1 : 0;
        int end = data.random() == RandomEffect.INTERCEPT ? 1 : 2;
        try (var random = output(dir, "random.tsv", "row", "column", "covariance");
             var variance = output(dir, "variance.tsv", "term", "variance", "std_dev");
             var subjects = output(dir, "subjects.tsv", "subject", "term", "estimate")) {
            for (int j = start; j < end; j++) {
                for (int k = start; k < end; k++)
                    random.printRecord(names[k], names[j], finite(f.random()[k][j]));
                variance.printRecord(names[j], f.random()[j][j], Math.sqrt(f.random()[j][j]));
                for (var e : f.effects().entrySet())
                    subjects.printRecord(e.getKey(), names[j], finite(e.getValue()[j]));
            }
            variance.printRecord("residual", f.sigma()*f.sigma(), f.sigma());
        }
        try (var obs = output(dir, "observations.tsv", "index", "subject", "time", "response", "marginal", "fitted", "residual")) {
            int index = 0;
            for (Row row : data.rows()) {
                double marginal = 0;
                for (int j = 0; j < p; j++) marginal += f.beta()[j] * row.x()[j];
                double[] b = f.effects().get(row.subject());
                double predicted = finite(marginal + b[0] + b[1] * row.time());
                obs.printRecord(++index, row.subject(), row.time(), row.response(), marginal, predicted,
                        finite(row.response() - predicted));
            }
        }
    }
}
