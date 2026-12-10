/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.PrintStream;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

public final class MvmapitUnivariateCli {
    private MvmapitUnivariateCli() {}
    public static final String HELP = """
        mvmapit univariate --genotypes X.tsv --phenotypes Y.tsv --trait NAME --out NEW
          [--covariates C1,C2] [--variants IDs.txt] [--test normal|davies|hybrid]
          [--threshold 0.05] [--accuracy 1e-8]
        X.tsv begins with variant then sample IDs; Y.tsv begins with sample then numeric columns. A varying phenotype is required.
        Focal IDs select output; all nonconstant genotypes contribute to each background.
        The default normal test reports signed moments. Hybrid recalibrates normal P <= threshold.
        Results, per-variant status, input hashes and warnings are written under NEW.
        """;

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return args.length == 0 ? 2 : 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("genotypes","phenotypes","trait",
                    "covariates","variants","test","threshold","accuracy","out"));
            return VariantScoreAnalysis.execute("mvMAPIT", "univariate", options, out, err,
                    (work, manifest, warnings) -> {
                String test = options.getOrDefault("test", "normal");
                if (!Set.of("normal","davies","hybrid").contains(test))
                    throw new IllegalArgumentException("Choose --test normal, davies or hybrid");
                double threshold = FollowupSupport.number(options, "threshold", .05);
                double accuracy = FollowupSupport.number(options, "accuracy", 1e-8);
                if (threshold < 0 || threshold > 1 || accuracy <= 0 || accuracy >= 1)
                    throw new IllegalArgumentException("Use --threshold in [0,1] and --accuracy in (0,1)");
                String trait = FollowupSupport.required(options, "trait");
                Path x = Path.of(FollowupSupport.required(options, "genotypes"));
                Path y = Path.of(FollowupSupport.required(options, "phenotypes"));
                Path selected = options.containsKey("variants") ? Path.of(options.get("variants")) : null;
                var data = MvMapitData.read(x, y, trait, options.get("covariates"), selected);
                var fit = new MvMapitMoments(data, !test.equals("normal"));
                manifest.put("genotypes_sha256", FollowupSupport.hash(x));
                manifest.put("phenotypes_sha256", FollowupSupport.hash(y));
                if (selected != null) manifest.put("variants_sha256", FollowupSupport.hash(selected));
                manifest.put("trait", trait);
                manifest.put("covariates", data.covariateNames());
                manifest.put("samples", data.sampleIds().size());
                manifest.put("variable_background_variants", fit.variableCount());
                manifest.put("constant_variants", data.variantIds().size() - fit.variableCount());
                manifest.put("test", test);
                manifest.put("threshold", threshold);
                manifest.put("accuracy", accuracy);
                manifest.put("reference", "mvMAPIT 2.0.3 univariate finite-data model");
                int finite = 0;
                var statuses = new TreeMap<String,Integer>();
                try (var table = VariantScoreAnalysis.output(work, "results.tsv", "variant", "trait",
                        "interaction_variance", "background_variance", "residual_variance", "pve",
                        "variance_of_estimate", "normal_se", "normal_z", "normal_p", "p_value", "method", "status")) {
                    for (int i = 0; i < data.variantIds().size(); i++) {
                        if (!data.selected()[i]) continue;
                        var row = fit.fit(i, test, threshold, accuracy);
                        table.printRecord(data.variantIds().get(i), trait, number(row.interaction()),
                                number(row.background()), number(row.residual()), number(row.pve()),
                                number(row.variance()), number(row.se()), number(row.z()), number(row.normalP()),
                                number(row.p()), row.method(), row.status());
                        statuses.merge(row.status(), 1, Integer::sum);
                        if (Double.isFinite(row.p())) finite++;
                    }
                }
                manifest.put("status_counts", statuses);
                manifest.put("reported_p_values", finite);
                if (fit.variableCount() < data.variantIds().size())
                    warnings.add("Constant genotype rows were excluded from every background. Selected constant rows have status CONSTANT_VARIANT and NA results.");
                for (Map.Entry<String,Integer> item : statuses.entrySet()) {
                    if (!item.getKey().equals("OK"))
                        warnings.add(item.getKey() + " (" + item.getValue() + " focal rows). " + recovery(item.getKey()));
                }
                if (finite == 0) warnings.add("No reportable focal P values. Inspect status in results.tsv and the sample and variant variation.");
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See mvmapit univariate --help.");
            return 2;
        }
    }

    private static String number(double value) {
        if (Double.isNaN(value)) return "NA";
        if (value == Double.POSITIVE_INFINITY) return "Inf";
        if (value == Double.NEGATIVE_INFINITY) return "-Inf";
        return Double.toString(value);
    }

    private static String recovery(String status) {
        return switch (status) {
            case "CONSTANT_VARIANT" -> "Choose a polymorphic focal variant.";
            case "FOCAL_COLLINEAR_WITH_COVARIATES" -> "Check whether a covariate duplicates the focal genotype.";
            case "SINGULAR_KERNEL_MOMENTS", "SINGULAR_NULL_MOMENTS" ->
                    "Check for duplicate variant profiles, redundant covariates and insufficient independent samples.";
            case "NEGATIVE_NORMAL_VARIANCE", "UNDEFINED_NORMAL_TEST", "ZERO_STANDARD_ERROR" ->
                    "Inspect the phenotype residuals and the variance of the moment estimate. A separate Davies test uses a different null distribution.";
            case "DAVIES_EIGENSOLVER_RETRY" -> "The second symmetric eigensolver converged; the reported P uses the Davies test on the same null covariance.";
            case "DAVIES_FALLBACK" -> "AS 155 could not resolve the requested tail; the reported P uses the saddlepoint approximation.";
            default -> "Inspect the null covariance and sample variation. Compare with the original R release.";
        };
    }
}
