/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.mr.PackageMrRegression;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.List;
import java.util.Set;

/** Source-qualified first-order IVW and ordinary MR-Egger. */
final class MendelianRandomizationNative {
    static final String HELP =
            """
mendelian-randomization ivw|egger --input harmonized.tsv [--ld signed.tsv] --out NEW
  --model default|fixed|random (IVW)     --distribution normal|t-dist (Egger: normal)
  --alpha 0.05                         --weights simple
Input: variant_id, beta_exposure, se_exposure, beta_outcome, se_outcome;
optional effect_allele and other_allele. Align both associations and signed LD to the same alleles.
LD: variant_id followed by all named variant columns; both axes are reordered by ID.
See docs/literature/mendelianrandomization/NATIVE.md. Original R commands handle other methods.
""";
    private static final Set<String> OPTIONS =
            Set.of("input", "ld", "model", "distribution", "alpha", "weights", "out");

    private MendelianRandomizationNative() {}

    static int run(String op, String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0
                || args.length == 1 && Set.of("-h", "--help", "help").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, OPTIONS);
            return VariantScoreAnalysis.execute(
                    "mendelian-randomization",
                    op,
                    options,
                    out,
                    err,
                    (dir, meta, warnings) -> {
                        var input = Path.of(FollowupSupport.required(options, "input"));
                        var ld = options.containsKey("ld") ? Path.of(options.get("ld")) : null;
                        double alpha = Double.parseDouble(options.getOrDefault("alpha", "0.05"));
                        String distribution = options.getOrDefault("distribution", "normal"),
                                model = options.getOrDefault("model", "default");
                        if (!options.getOrDefault("weights", "simple").equals("simple"))
                            throw new IOException(
                                    "Native regression supports simple first-order weights. Use the"
                                        + " original R operation for other weighting");
                        String inputHash = FollowupSupport.hash(input),
                                ldHash = ld == null ? null : FollowupSupport.hash(ld);
                        var data = MendelianRandomizationData.read(input, ld);
                        if (!inputHash.equals(FollowupSupport.hash(input))
                                || ld != null && !ldHash.equals(FollowupSupport.hash(ld)))
                            throw new IOException(
                                    "Input changed while reading. Retry with a stable copy");
                        int n = data.instruments().size();
                        int weak = 0;
                        for (var v : data.instruments())
                            if (Math.abs(v.exposureEffect() / v.exposureStandardError())
                                    < Math.sqrt(10)) weak++;
                        if (weak > 0)
                            warnings.add(
                                    weak
                                            + " of "
                                            + n
                                            + " instruments have marginal exposure F below 10."
                                            + " Review their strength and report sensitivity to"
                                            + " weak instruments.");
                        if (op.equals("ivw")) {
                            var fit =
                                    PackageMrRegression.ivw(
                                            data.instruments(),
                                            data.ld(),
                                            model,
                                            distribution,
                                            alpha);
                            var v = fit.effect();
                            try (var w =
                                    VariantScoreAnalysis.output(
                                            dir,
                                            "ivw.tsv",
                                            "model",
                                            "distribution",
                                            "snps",
                                            "estimate",
                                            "std_error",
                                            "ci_lower",
                                            "ci_upper",
                                            "p_value",
                                            "rse",
                                            "heterogeneity_q",
                                            "heterogeneity_p",
                                            "f_stat",
                                            "alpha",
                                            "correlated")) {
                                w.printRecord(
                                        fit.model(),
                                        distribution,
                                        n,
                                        number(v.estimate()),
                                        number(v.standardError()),
                                        number(v.lower()),
                                        number(v.upper()),
                                        number(v.pValue()),
                                        number(fit.rse()),
                                        number(fit.q()),
                                        number(fit.qP()),
                                        number(fit.strength()),
                                        alpha,
                                        ld != null);
                            }
                            if (n == 1)
                                warnings.add(
                                        "One instrument supplies a Wald ratio. Heterogeneity is"
                                            + " undefined. Use normal inference for a finite"
                                            + " interval.");
                            if (!Double.isFinite(fit.strength()))
                                warnings.add(
                                        "The reported F statistic is nonfinite. Check exposure"
                                            + " standard errors and signed LD scaling.");
                            if (ld == null && n > 1 && fit.rse() < 1e-12)
                                warnings.add(
                                        "Nearly exact regression. R's weighted regression can"
                                            + " return undefined standard errors or tiny rounding"
                                            + " residuals. Inspect the input precision and use"
                                            + " ivw-original for the exact upstream result.");
                            termWarnings(v, warnings);
                            meta.put("resolved_model", fit.model());
                        } else if (op.equals("egger")) {
                            if (options.containsKey("model") || !distribution.equals("normal"))
                                throw new IOException(
                                        "For native Egger omit --model and use --distribution"
                                            + " normal. Use egger-original for t inference.");
                            if (data.instruments().stream().anyMatch(v -> v.exposureEffect() == 0))
                                throw new IOException(
                                        "Zero exposure effect has no positive exposure orientation."
                                            + " Check the SNP or use egger-original to inspect its"
                                            + " R result.");
                            var fit =
                                    PackageMrRegression.egger(data.instruments(), data.ld(), alpha);
                            try (var w =
                                    VariantScoreAnalysis.output(
                                            dir,
                                            "egger.tsv",
                                            "term",
                                            "model",
                                            "distribution",
                                            "snps",
                                            "estimate",
                                            "std_error",
                                            "ci_lower",
                                            "ci_upper",
                                            "p_value",
                                            "rse",
                                            "heterogeneity_q",
                                            "heterogeneity_p",
                                            "i_squared",
                                            "alpha",
                                            "correlated")) {
                                for (String label : List.of("slope", "intercept")) {
                                    var v = label.equals("slope") ? fit.effect() : fit.intercept();
                                    w.printRecord(
                                            label,
                                            "random",
                                            "normal",
                                            n,
                                            number(v.estimate()),
                                            number(v.standardError()),
                                            number(v.lower()),
                                            number(v.upper()),
                                            number(v.pValue()),
                                            number(fit.rse()),
                                            number(fit.q()),
                                            number(fit.qP()),
                                            number(fit.iSquared()),
                                            alpha,
                                            ld != null);
                                    termWarnings(v, warnings);
                                }
                            }
                            if (ld == null && fit.iSquared() < .90)
                                warnings.add(
                                        "MR-Egger I-squared is below 0.90. Consider regression"
                                            + " dilution when interpreting the slope.");
                            if (ld == null && fit.rse() < 1e-12)
                                warnings.add(
                                        "Nearly exact Egger regression. Inspect the reported"
                                            + " residual precision and compare with"
                                            + " egger-original.");
                            meta.put("resolved_model", "random");
                        } else throw new IOException("Specify ivw or egger");
                        meta.put("input_sha256", inputHash);
                        if (ld != null) meta.put("signed_ld_sha256", ldHash);
                        meta.put("engine", "native-java");
                        meta.put("distribution", distribution);
                        meta.put("alpha", alpha);
                        meta.put("snps", n);
                    });
        } catch (Exception ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See mendelian-randomization --help.");
            return 2;
        }
    }

    private static void termWarnings(PackageMrRegression.Term term, List<String> warnings) {
        if (!Double.isFinite(term.estimate())
                || !Double.isFinite(term.standardError())
                || !Double.isFinite(term.lower())
                || !Double.isFinite(term.upper())
                || !Double.isFinite(term.pValue()))
            warnings.add(
                    "Undefined or nonfinite inference is retained. Inspect instrument count, design"
                        + " rank and precision before interpretation.");
        else if (term.pValue() == 0)
            warnings.add(
                    "The P value rounded to zero. Report the numerical limit when interpreting"
                        + " significance.");
    }

    private static String number(double x) {
        return Double.isNaN(x) ? "NA" : Double.toString(x);
    }
}
