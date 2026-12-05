/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

/** Score predeclared sets and retain the outcome for every tested set. */
final class SeakNativeRun {
    private SeakNativeRun() {}
    record Fit(SeakNativeStatistics.NullModel model, String error) {}

    private static Fit fit(SeakData.Cohort cohort, double[][] extra, boolean binary) {
        try { return new Fit(SeakNativeStatistics.fit(cohort.y(), SeakData.append(cohort.x(), extra), binary), null); }
        catch (RuntimeException e) { return new Fit(null, detail(e)); }
    }

    private static String detail(RuntimeException e) {
        return Objects.toString(e.getMessage(), e.getClass().getSimpleName()).replace('\n', ' ').replace('\r', ' ').replace('\t', ' ');
    }

    static void run(Map<String,String> options, Map<String,Path> inputs, Path results) throws IOException {
        var warnings = new ArrayList<String>();
        String trait = options.getOrDefault("trait","quantitative"), kernel = options.getOrDefault("kernel","linear");
        boolean binary = trait.equals("binary"), burden = kernel.equals("burden");
        String covariates = options.getOrDefault("covariates","");
        List<String> cov = covariates.isEmpty() ? List.of() : Arrays.asList(covariates.split(",", -1));
        SeakData.Cohort cohort = SeakData.cohort(inputs.get("samples"), options.getOrDefault("phenotype","phenotype"), cov, binary, warnings);
        SeakData.Matrix scores = inputs.containsKey("deeprvat") ? SeakData.deepScores(inputs.get("deeprvat"), cohort) : SeakData.scores(inputs.get("scores"), cohort);
        var sets = SeakData.sets(inputs.get("sets"), scores, false);
        SeakData.Matrix conditions = inputs.containsKey("condition") ? SeakData.scores(inputs.get("condition"), cohort) : null;
        List<SeakData.Feature> allConditions = conditions == null ? List.of() : conditions.features.stream().map(id -> new SeakData.Feature(id, 1)).toList();
        Map<String,List<SeakData.Feature>> map = inputs.containsKey("condition-sets") ? SeakData.sets(inputs.get("condition-sets"), conditions, true) : null;
        if (map != null && !sets.keySet().containsAll(map.keySet())) throw new IOException("The conditioning map contains a set absent from the requested tests.");
        Files.createDirectory(results);
        Path tests = results.resolve("tests.tsv");
        int reported = 0, diagnostic = 0, unmapped = 0;
        Fit common = null, last = null;
        List<SeakData.Feature> lastTerms = null;
        try (var out = Files.newBufferedWriter(tests)) {
            FollowupSupport.row(out, SeakCli.HEADER.toArray(String[]::new));
            for (var entry : sets.entrySet()) {
                String name = entry.getKey();
                var terms = map == null ? allConditions : map.getOrDefault(name, List.of());
                String conditioning = terms.isEmpty() ? "none" : options.getOrDefault("condition-mode","covariate");
                if (conditions != null && terms.isEmpty()) unmapped++;
                double[][] g1 = scores.select(entry.getValue(), burden), g2 = null;
                Fit selected;
                if (conditioning.equals("covariate")) {
                    if (!terms.equals(lastTerms)) {
                        last = fit(cohort, conditions.select(terms, false), binary);
                        lastTerms = terms;
                    }
                    selected = last;
                } else {
                    if (common == null) common = fit(cohort, null, binary);
                    selected = common;
                    if (conditioning.equals("g2")) g2 = conditions.select(terms, false);
                }
                String q = "NA", p = "NA", beta = "NA", variance = "NA", method = "not-run", status = "unreportable";
                var notes = new ArrayList<String>();
                if (selected.error() != null) notes.add("Null model failed. " + selected.error() + " Check the phenotype and covariates.");
                else {
                    try {
                        var result = selected.model().test(g1, g2, options.getOrDefault("method","auto"));
                        q = Double.toString(result.statistic());
                        p = Double.toString(result.pvalue());
                        method = result.method();
                        if (!binary && g1[0].length == 1 && g2 == null) {
                            beta = Double.toString(result.beta());
                            variance = Double.toString(result.variance());
                        }
                        notes.addAll(result.warnings());
                        if (Double.isFinite(result.statistic()) && result.pvalue() >= 0 && result.pvalue() <= 1) {
                            status = "reported";
                            reported++;
                        } else notes.add("The statistic or probability cannot support inference. Check score variation and model convergence.");
                    } catch (RuntimeException e) {
                        notes.add("Numeric test failed. " + detail(e) + " Inspect score variation and conditioning.");
                    }
                }
                if (!notes.isEmpty()) diagnostic++;
                FollowupSupport.row(out, new String[]{name, Integer.toString(cohort.y().length), Integer.toString(entry.getValue().size()),
                        Integer.toString(terms.size()), trait, kernel, conditioning, q, p, method, beta, variance, status, String.join(" | ", notes)});
            }
        }
        if (unmapped > 0) warnings.add(unmapped + " sets had no mapped conditioning features and used the unconditioned null.");
        if (diagnostic > 0) warnings.add(diagnostic + " sets produced numerical diagnostics. Read the status and message columns in tests.tsv.");
        int unusable = sets.size() - reported;
        if (unusable > 0) warnings.add(0, (reported == 0 ? "UNREPORTABLE ANALYSIS. " : "UNREPORTABLE SETS. ") + unusable + " of " + sets.size()
                + " tests cannot support inference. Inspect the genotype variation, covariates and model convergence before rerunning.");
        var summary = new LinkedHashMap<String,Object>();
        summary.put("status", reported == 0 ? "unreportable" : warnings.isEmpty() ? "completed" : "completed-with-warnings");
        summary.put("warnings", warnings);
        summary.put("sample_count", cohort.y().length);
        summary.put("input_sample_count", cohort.positions().size());
        summary.put("dropped_missing_phenotype", cohort.positions().size() - cohort.y().length);
        summary.put("test_count", sets.size());
        summary.put("reported_count", reported);
        summary.put("unreportable_count", unusable);
        summary.put("unmapped_condition_sets", unmapped);
        summary.put("kernel", kernel);
        summary.put("trait", trait);
        summary.put("source_commit", SeakCli.COMMIT);
        summary.put("implementation", "native-java-seak-0.4.3");
        summary.put("outputs_sha256", Map.of("tests.tsv", FollowupSupport.hash(tests)));
        Files.writeString(results.resolve("run.json"), RegenieRuntime.json(summary) + "\n");
    }
}
