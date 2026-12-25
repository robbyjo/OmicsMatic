/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.options;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class FamilyFitCli {
    private FamilyFitCli() {}

    private static final String HELP = """
            family-fit --pedigree pedigree.tsv --out NEW
            family-fit --pedigree pedigree.tsv --phenotypes traits.tsv --out NEW
              [--profile source|methods] [--method ml|reml] [--scale relationship|kinship]
              [--exclude body-exclusions.tsv | --trait COLUMN]
              Pedigree TSV: FID IID father mother sex. Use 0 for both unknown parents.
              Sex 1 male, 2 female, 0 unknown. Fit within and across families in Java.
              Phenotype TSV: FID IID sample age bmi body_fat whr Glucose HDL_cholesterol Total_cholesterol.
              Default P173 source fits the six traits using ML, 2K, age and sex. BMI uses a natural log.
              The methods profile adds arithmetic age squared. Specify --trait to fit one raw outcome
              instead of the six filtered traits. See docs/literature/family-fit.md.
              Review screening.tsv, summary.tsv and WARNINGS.md. No participant data are downloaded.
              SKIP3 missing input or no estimable outcome. FAIL2 invalid input.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = options(args, Set.of("pedigree", "phenotypes", "exclude", "profile",
                    "method", "scale", "trait", "out"));
            return VariantScoreAnalysis.execute("family-fit", "analysis", opts, out, err,
                    (dir, meta, warnings) -> analyze(opts, dir, meta, warnings));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See family-fit --help.");
            return 2;
        }
    }

    private static String choice(Map<String,String> opts, String key, String first, String second) throws IOException {
        String value = opts.getOrDefault(key, first).toLowerCase(Locale.ROOT);
        if (!value.equals(first) && !value.equals(second))
            throw new IOException("Choose --" + key + " " + first + " or " + second);
        return value;
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> meta,
                                List<String> warnings) throws IOException {
        var files = new LinkedHashMap<String,Pin>();
        files.put("pedigree", input(opts, "pedigree"));
        for (var k : List.of("phenotypes", "exclude")) if (opts.containsKey(k)) files.put(k, input(opts, k));
        if (!files.containsKey("phenotypes") && !Set.of("pedigree", "out").containsAll(opts.keySet()))
            throw new IOException("Fit options require --phenotypes");
        var data = new FamilyData(files.get("pedigree").path());
        meta.put("families", data.families.size());
        try (var kin = output(dir, "kinship.tsv", "FID", "IID1", "IID2", "kinship", "relationship")) {
            for (var entry : data.families.entrySet()) {
                var pedigree = entry.getValue();
                var ids = pedigree.individualIds();
                for (int i = 0; i < ids.size(); i++) for (int j = i; j < ids.size(); j++) {
                    double a = pedigree.relationship(ids.get(i), ids.get(j));
                    kin.printRecord(entry.getKey(), ids.get(i), ids.get(j), a / 2, a);
                }
            }
        }
        if (files.containsKey("phenotypes")) {
            boolean study = !opts.containsKey("trait");
            String trait = opts.get("trait");
            if (!study && (!trait.matches("[A-Za-z][A-Za-z0-9_.-]*") || Set.of("FID","IID","age","sample").contains(trait)
                    || files.containsKey("exclude")))
                throw new IOException("Use a numeric outcome column name with --trait and omit --exclude");
            var traits = study ? FamilyData.TRAITS : List.of(trait);
            var exclude = files.get("exclude");
            data.load(files.get("phenotypes").path(), traits, exclude == null ? null : exclude.path(), warnings);
            String profile = choice(opts, "profile", "source", "methods");
            String method = choice(opts, "method", "ml", "reml");
            String scale = choice(opts, "scale", "relationship", "kinship");
            boolean square = profile.equals("methods");
            meta.put("profile", profile);
            meta.put("method", method);
            meta.put("scale", scale);
            meta.put("p173_filters", study);
            meta.put("traits", traits);
            if (study) {
                warnings.add(square ? "METHODS. This fit adds arithmetic age squared. The published R formula includes age only once."
                        : "SOURCE. The authors' R formula age + age^2 includes age once. Use --profile methods for a quadratic term.");
                if (exclude == null) warnings.add("No manual body-trait exclusions supplied. The authors removed four individuals. "
                        + "Supply your own reviewed --exclude table when applicable.");
            }
            fit(dir, data, traits, study, square, method, scale, warnings);
        }
        var digests = new LinkedHashMap<String,String>();
        for (var file : files.entrySet()) {
            file.getValue().check();
            digests.put(file.getKey(), file.getValue().sha256());
        }
        meta.put("input_sha256", digests);
    }

    private static void fit(Path dir, FamilyData data, List<String> traits, boolean study, boolean square,
                            String method, String scale, List<String> warnings) throws IOException {
        int completed = 0;
        String[] terms = square ? new String[]{"intercept", "age", "age_sq", "sex2"}
                : new String[]{"intercept", "age", "sex2"};
        try (var summary = output(dir, "summary.tsv", "trait", "n", "status", "method", "scale",
                     "sigma2", "var_family", "loglik");
             var coef = output(dir, "coefficients.tsv", "trait", "term", "estimate", "se");
             var screening = output(dir, "screening.tsv", "trait", "FID", "IID", "sample", "reason");
             var residuals = output(dir, "residuals.tsv", "trait", "FID", "IID", "sample", "observed",
                     "fixed", "random", "residual", "z")) {
            for (int j = 0; j < traits.size(); j++) {
                String trait = traits.get(j);
                var screen = data.select(j, study);
                var kept = screen.retained();
                for (var row : data.rows())
                    screening.printRecord(trait, row.id().family(), row.id().person(), row.sample(),
                            screen.reasons().get(row.id()));
                FamilyFit.Result result;
                try {
                    result = new FamilyFit(data.families, kept, square, method.equals("reml")).fit(scale.equals("kinship"));
                } catch (FamilyFit.Unestimable e) {
                    warnings.add("SKIPPED " + trait + ". " + e.getMessage() + ". Check the pedigree, covariates and exclusions.");
                    summary.printRecord(trait, kept.size(), "SKIPPED", method, scale, "NA", "NA", "NA");
                    continue;
                }
                if (result.status().equals("BOUNDARY_ZERO"))
                    warnings.add("BOUNDARY_ZERO " + trait + ". The maximum is at zero family variance. Review the model.");
                summary.printRecord(trait, kept.size(), result.status(), method, scale, result.sigma2(),
                        result.familyVariance(), result.logLik());
                for (int k = 0; k < terms.length; k++)
                    coef.printRecord(trait, terms[k], result.estimates()[k], result.se()[k]);
                try (var pheno = Files.newBufferedWriter(dir.resolve(study ? trait + "_res.phen" : "outcome.phen"))) {
                    pheno.write("FID IID " + trait + "\n");
                    for (int i = 0; i < kept.size(); i++) {
                        var item = kept.get(i);
                        var row = item.subject();
                        residuals.printRecord(trait, row.id().family(), row.id().person(), row.sample(), item.value(),
                                result.fixed()[i], result.random()[i], result.residual()[i], result.z()[i]);
                        pheno.write(row.sample() + " " + row.sample() + " " + result.z()[i] + "\n");
                    }
                }
                completed++;
            }
        }
        if (completed == 0)
            throw new VariantScoreAnalysis.Unavailable("No estimable trait. Check the reported reasons and sample coverage");
    }
}
