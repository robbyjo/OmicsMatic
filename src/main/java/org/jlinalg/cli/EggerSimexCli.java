/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import jdistlib.T;
import org.jlinalg.mr.EggerSimex;
import org.jlinalg.mr.EggerSimex.*;

final class EggerSimexCli {
    static final String HELP = """
mendelian-randomization egger-simex --input harmonized.tsv --out NEW
  --policy always|p125     --i2 gx|weighted     --seed 1     --simulations 100
  --lambda 0.5,1,1.5,2     --fit quadratic|linear     --variance-fit quadratic|linear
  --alpha 0.05
Supply one aligned pair with independent variants, one row per variant_id, beta_exposure,
se_exposure, beta_outcome and se_outcome. Preserve input order for R seed comparisons.
Default always runs SIMEX. The optional P125 rule requires an explicit --i2 choice.
Below 0.6 suppress the estimate, through 0.8 use SIMEX, above 0.8 use ordinary MR-Egger.
Read WARNINGS.md before interpreting results. See docs/literature/egger-simex.md.
""";
    private static final Set<String> OPTIONS = Set.of("input", "out", "policy", "i2", "seed",
            "simulations", "lambda", "fit", "variance-fit", "alpha");
    private EggerSimexCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("-h", "--help", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute("mendelian-randomization", "egger-simex", options, out, err,
                    (dir, meta, warnings) -> analyze(options, dir, meta, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See mendelian-randomization egger-simex --help.");
            return 2;
        }
    }

    private static <E extends Enum<E>> E choice(Map<String,String> o, String key, E fallback) {
        if (!o.containsKey(key)) return fallback;
        try {
            return Enum.valueOf(fallback.getDeclaringClass(), o.get(key).toUpperCase(Locale.ROOT));
        } catch (IllegalArgumentException ex) {
            throw new IllegalArgumentException("Check --" + key + ". Choose from "
                    + Arrays.toString(fallback.getDeclaringClass().getEnumConstants()).toLowerCase(Locale.ROOT));
        }
    }

    private static void analyze(Map<String,String> o, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws Exception {
        Path input = Path.of(FollowupSupport.required(o, "input"));
        Policy policy = choice(o, "policy", Policy.ALWAYS);
        if (policy == Policy.P125) FollowupSupport.required(o, "i2");
        double alpha = FollowupSupport.number(o, "alpha", 0.05);
        if (!(alpha > 0 && alpha < 1)) throw new IllegalArgumentException("--alpha must be between 0 and 1");
        Settings settings = new Settings(policy, choice(o, "i2", Diagnostic.GX),
                FollowupSupport.integer(o, "simulations", 100, 2, Integer.MAX_VALUE),
                FollowupSupport.integer(o, "seed", 1, Integer.MIN_VALUE + 1, Integer.MAX_VALUE),
                Arrays.stream(o.getOrDefault("lambda", "0.5,1,1.5,2").split(",", -1))
                        .map(Double::valueOf).toList(),
                choice(o, "fit", Fit.QUADRATIC), choice(o, "variance-fit", Fit.QUADRATIC));

        String hash = FollowupSupport.hash(input);
        var data = MendelianRandomizationData.read(input, null).instruments();
        if (!hash.equals(FollowupSupport.hash(input)))
            throw new IllegalArgumentException("Input changed while reading. Retry with a stable copy");
        var result = EggerSimex.analyze(data, settings);
        int n = data.size();
        meta.put("engine", "native-java");
        meta.put("input_sha256", hash);
        meta.put("snps", n);
        meta.put("reoriented", result.flipped());
        meta.put("diagnostic", settings.diagnostic().name());
        meta.put("policy", policy.name());
        meta.put("decision", result.decision().name());
        meta.put("seed", settings.seed());
        meta.put("rng", "R Mersenne-Twister/Inversion");
        meta.put("simulations_per_lambda", result.decision() == Decision.SIMEX ? settings.simulations() : 0);
        meta.put("lambda", settings.lambdas());
        meta.put("fit", settings.fit().name());
        meta.put("variance_fit", settings.varianceFit().name());
        meta.put("alpha", alpha);
        if (result.weak() > 0)
            warnings.add(result.weak() + " marginal exposure F values are below 10. Review instrument strength.");
        if (result.essentiallyPerfect())
            warnings.add("The ordinary fit is essentially perfect. Check residual precision and model rank.");
        if (policy == Policy.P125) {
            warnings.add("P125 uses an assumed inclusive interval. The supplement does not establish the selection"
                    + " statistic and contains discordant rows. Verify the rule before applying it to a study.");
            if (EggerSimex.decide(policy, result.gx().iSquared()) != EggerSimex.decide(policy, result.weighted().iSquared()))
                warnings.add("The two I-squared definitions select different actions. Check --i2 and report both diagnostics.");
        }
        try (var w = VariantScoreAnalysis.output(dir, "diagnostics.tsv", "n", "q_gx", "i2_gx",
                "q_weighted", "i2_weighted", "diagnostic", "decision", "weak_f_below_10")) {
            w.printRecord(n, result.gx().q(), result.gx().iSquared(), result.weighted().q(),
                    result.weighted().iSquared(), settings.diagnostic(), result.decision(), result.weak());
        }
        if (result.decision() == Decision.SUPPRESS) {
            warnings.add("SUPPRESS. Selected I-squared is below 0.6. No MR-Egger estimate is reported.");
            return;
        }
        try (var w = VariantScoreAnalysis.output(dir, "path.tsv", "lambda", "intercept", "slope",
                "intercept_variance", "covariance", "slope_variance")) {
            for (Point point : result.path()) {
                var r = point.regression();
                w.printRecord(point.lambda(), r.intercept(), r.slope(), r.interceptVariance(), r.covariance(), r.slopeVariance());
            }
        }
        var r = result.selected();
        if (!(r.interceptVariance() > 0 && r.slopeVariance() > 0
                && Math.abs(r.covariance()) < Math.sqrt(r.interceptVariance()) * Math.sqrt(r.slopeVariance())))
            warnings.add("The selected covariance is not positive definite. Avoid joint inference."
                    + " Check the data, simulation count and variance curve. Signed variances are preserved.");
        try (var w = VariantScoreAnalysis.output(dir, "results.tsv", "term", "estimate", "variance",
                "se", "df", "t", "p_value", "lower", "upper", "covariance", "method")) {
            term(w, "intercept", r.intercept(), r.interceptVariance(), r.covariance(), n - 2, alpha, result.decision(), warnings);
            term(w, "slope", r.slope(), r.slopeVariance(), r.covariance(), n - 2, alpha, result.decision(), warnings);
        }
    }

    private static void term(VariantScoreAnalysis.TableWriter w, String term, double estimate, double variance,
                             double covariance, int df, double alpha, Decision decision, List<String> warnings)
            throws java.io.IOException {
        if (variance < 0) {
            warnings.add("Negative extrapolated variance for " + term + ". SE, test and interval are unavailable."
                    + " Inspect path.tsv and check independent seeds before drawing conclusions.");
            w.printRecord(term, estimate, variance, "NA", df, "NA", "NA", "NA", "NA", covariance, decision);
            return;
        }
        double se = Math.sqrt(variance);
        double t = estimate / se;
        double p = 2 * T.cumulative(Math.abs(t), df, false, false);
        double width = T.quantile(alpha / 2, df, false, false) * se;
        if (!Double.isFinite(t) || !Double.isFinite(p) || !Double.isFinite(width) || p == 0)
            warnings.add("Numerical limit for " + term + ". Check the standard errors, precision and interval.");
        w.printRecord(term, estimate, variance, se, df, t, p, estimate - width, estimate + width, covariance, decision);
    }
}
