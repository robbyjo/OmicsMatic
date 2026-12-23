/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.xwas.LdscSegRegression;
import org.jlinalg.xwas.LdscSegRegression.Test;
import static org.jlinalg.cli.AnalysisFileSupport.input;
import static org.jlinalg.cli.FollowupSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

final class LdscSeg {
    private LdscSeg() {}

    static final Set<String> OPTIONS = Set.of("scores", "counts", "tests", "trait", "family",
            "blocks", "intercept", "chisq-max", "out");
    static final String HELP = """
        ldsc-tools h2-cts --scores TSV --counts TSV --tests TSV --trait NAME --family NAME --out NEW
          [--blocks 200] [--intercept free|1] [--chisq-max POSITIVE]
        Native LDSC-SEG for prepared, aligned, genome-ordered scores. Each model tests its target
        conditional on the listed controls and every shared baseline. Supply the complete family.
        Scores: SNP Z N weight_ld_score then every score in counts order. Counts: annotation M role
        (target, control or baseline). Tests: name target controls (comma list or -). Tab separators.
        Read WARNINGS.md. SKIP3 means restore missing files. On FAIL2 check the complete design,
        column order and delete blocks. Retry with a new output. See docs/literature/ldsc-seg.md.
        """;

    static void run(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                    List<String> warnings) throws IOException {
        String family = LdscSegPanel.label(required(opts, "family"), "family");
        String trait = LdscSegPanel.label(required(opts, "trait"), "trait");
        int blocks = integer(opts, "blocks", 200, 2, 10000);
        Double fixed = switch (opts.getOrDefault("intercept", "free")) {
            case "free" -> null;
            case "1" -> 1.0;
            default -> throw new IOException("Use --intercept free or 1");
        };
        Double cutoff = opts.containsKey("chisq-max") ? number(opts, "chisq-max", 0) : null;
        var scores = input(opts, "scores");
        var counts = input(opts, "counts");
        var plan = input(opts, "tests");
        var panel = LdscSegPanel.read(scores.path(), counts.path(), plan.path());
        int rows = panel.z().length;
        if (rows < 200_000)
            warnings.add("WARNING. Fewer than 200,000 SNPs before filtering. Check reference overlap and regression stability.");
        warnings.add("WARNING. Verify ancestry, genome order, reference counts and control annotations. "
                + "Results use unadjusted positive-tail tests. Correct the complete family with ldsc-tools annotations.");
        List<Test> results = new ArrayList<>();
        int clamped = 0, outside = 0;
        try (var table = output(dir, "annotations.tsv", "family", "family_size", "trait",
                     "annotation", "coefficient", "coefficient_se");
             var fits = output(dir, "diagnostics.tsv", "name", "target", "controls", "baseline_count",
                     "input_snps", "retained_snps", "chisq_max", "blocks", "intercept", "initial_h2",
                     "weighting_h2", "z", "log_p");
             var deletes = output(dir, "deletes.tsv", "name", "block", "retained_start", "retained_end", "coefficient")) {
            for (var model : panel.models()) {
                LdscSegRegression.Fit fit;
                try {
                    fit = LdscSegRegression.fit(model.name(), panel.z(), panel.n(), panel.weights(),
                            panel.design(model), model.counts(), blocks, fixed, cutoff);
                } catch (IllegalArgumentException | ArithmeticException e) {
                    throw new IOException("Check model " + model.name() + ". " + e.getMessage(), e);
                }
                var regression = fit.regression();
                var test = fit.test();
                if (regression.initialH2() != regression.weightingH2()) clamped++;
                if (regression.totalH2() < 0 || regression.totalH2() > 1
                        || Arrays.stream(regression.estimates(), 0, regression.annotations()).anyMatch(x -> x < 0))
                    outside++;
                var controls = model.columns().stream().filter(c -> c.role().equals("control"))
                        .map(LdscSegPanel.Column::name).toList();
                table.printRecord(family, panel.models().size(), trait, test.name(), test.coefficient(), test.se());
                fits.printRecord(test.name(), model.columns().get(0).name(),
                        controls.isEmpty() ? "-" : String.join(",", controls),
                        model.columns().size() - 1 - controls.size(), rows, fit.retained(), fit.cutoff(),
                        fit.blocks(), regression.estimates()[regression.annotations()], regression.initialH2(),
                        regression.weightingH2(), test.z(), LdscAnnotations.Value.normal(test.z()).logP());
                int[] boundaries = regression.separators();
                double[][] values = regression.deleteValues();
                for (int i = 0; i < fit.blocks(); i++)
                    deletes.printRecord(test.name(), i+1, boundaries[i], boundaries[i+1], values[i][0]);
                results.add(test);
            }
        }
        if (clamped > 0) warnings.add("WARNING. Initial weighting h2 bounded to [0,1] in " + clamped
                + " models. Review diagnostics.tsv. Final coefficients remain unchanged.");
        if (outside > 0) warnings.add("WARNING. " + outside
                + " models have negative coefficients or allocation totals outside [0,1]. Review the design.");
        if (results.stream().anyMatch(t -> t.p() == 0))
            warnings.add("WARNING. Probability underflow. Use log_p in diagnostics.tsv for displayed zeroes.");
        results.sort(Comparator.comparingDouble(Test::p));
        try (var ranked = output(dir, "cell_type_results.txt", "Name", "Coefficient",
                "Coefficient_std_error", "Coefficient_P_value")) {
            for (Test t : results) ranked.printRecord(t.name(), t.coefficient(), t.se(), t.p());
        }
        Map<String,String> hashes = new LinkedHashMap<>();
        for (var pin : List.of(scores, counts, plan)) {
            pin.check();
            if (!pin.sha256().equals(hash(pin.path()))) throw new IOException("Input changed during run " + pin.path());
            pin.check();
            hashes.put(pin.path().toString(), pin.sha256());
        }
        manifest.put("inputs_sha256", hashes);
        manifest.put("method", "LDSC-SEG prepared joint Hsq with fixed initial weights");
        manifest.put("family_size", results.size());
        manifest.put("input_snps", rows);
    }
}
