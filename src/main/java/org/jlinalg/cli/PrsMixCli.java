/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.FollowupSupport.required;

/** PRSmix and PRSmix+ equations for externally screened PRSs, with explicit training folds. */
final class PrsMixCli {
    private PrsMixCli() {}

    private static final String HELP = """
            prsmix combine --input TSV --screen TSV --target NAME --alpha A --lambdas L1,L2,... --out NEW
              [--mode plus|target] [--family binomial|gaussian] [--covariates A,B,...] [--effects TSV]
            Native Java. Supply precomputed scores for one cluster. Default is cross-trait plus and binomial.
            Input columns: sample_id, fold, response, named scores and any numeric covariates.
            Folds 1..5 are training folds, 0 is independent validation. Binary response is 0 or 1.
            Screen columns: score, trait, power, p. Use training-only statistics. Requires power > .95 and p <= .05.
            Use 0 <= alpha <= 1 and a strictly decreasing positive lambda grid. All predictors are penalized.
            Optional effects: variant, effect_allele, other_allele, score, beta. Harmonize alleles before running.
            Check WARNINGS.md and docs/prsmix.md for assumptions. The original PRSmix package is not invoked.
            SKIP3. Restore missing files. FAIL2. Correct named columns, folds or fit and choose a fresh output.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            if (!args[0].equals("combine")) throw new IllegalArgumentException("Choose combine");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),
                    Set.of("input","screen","target","mode","effects","covariates","family","lambdas","alpha","out"));
            return VariantScoreAnalysis.execute("prsmix","combine",opts,out,err,(dir,m,w) -> analyze(opts,dir,m,w));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". Check prsmix --help and retry.");
            return 2;
        }
    }

    private static double[] grid(String text) throws IOException {
        String[] fields = text.split(",",-1);
        if (fields.length < 2) throw new IOException("Supply at least two lambdas");
        double[] result = new double[fields.length];
        for (int i = 0; i < fields.length; i++) {
            result[i] = number(fields[i],"lambda");
            if (result[i] <= 0 || (i > 0 && result[i] >= result[i-1]))
                throw new IOException("Use a strictly decreasing positive lambda grid");
        }
        return result;
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> m, List<String> warnings)
            throws IOException {
        String target = required(opts,"target"), mode = opts.getOrDefault("mode","plus");
        String family = opts.getOrDefault("family","binomial");
        if (!Set.of("plus","target").contains(mode)) throw new IOException("Choose --mode plus or target");
        if (!Set.of("binomial","gaussian").contains(family)) throw new IOException("Choose binomial or gaussian");
        double alpha = number(required(opts,"alpha"),"alpha");
        if (alpha < 0 || alpha > 1) throw new IOException("Set --alpha between 0 and 1");
        double[] lambdas = grid(required(opts,"lambdas"));
        Map<String,Pin> pins = new LinkedHashMap<>();
        for (var name : List.of("input","screen","effects"))
            if (!name.equals("effects") || opts.containsKey(name)) pins.put(name,input(opts,name));
        Map<String,String> hashes = new LinkedHashMap<>();
        pins.forEach((k,v) -> hashes.put(k,v.sha256()));
        m.put("ensemble_sha256",hashes);
        m.put("model",Map.of("method","published PRSmix equations with explicit Java glmnet path",
                "target",target,"mode",mode,"family",family,"alpha",alpha,"folds",5,"validation",0));
        var selected = PrsMixTables.select(pins.get("screen").path(),dir,target,mode);
        var data = PrsMixTables.read(pins.get("input").path(),selected,opts.get("covariates"),family,lambdas,alpha);
        var fit = PrsMixFit.fit(data,dir);
        if (pins.containsKey("effects"))
            PrsMixTables.project(pins.get("effects").path(),dir,selected,fit.weights());
        m.put("training_samples",data.training().y().length);
        m.put("validation_samples",data.test().size());
        m.put("selected_scores",selected.selected().size());
        m.put("selected_lambda",fit.lambda());
        for (var pin : pins.values()) pin.check();
        warnings.add("Independent Java fit. Use training-only screening statistics and independent validation. "
                + "Verify alpha, lambda grid and covariate penalties. Package defaults and the TPMI cohort were not reproduced.");
        if (data.covariates() == 0) warnings.add("No adjustment covariates supplied. The TPMI study adjusted its score models.");
        if (selected.selected().values().stream().allMatch(target::equals) && mode.equals("plus"))
            warnings.add("No other-trait score passed screening. The fitted model uses only target-trait scores.");
        if (fit.weights().values().stream().allMatch(b -> b == 0))
            warnings.add("All genetic weights are zero. The fitted model contains no genetic signal at the chosen penalty.");
    }
}
