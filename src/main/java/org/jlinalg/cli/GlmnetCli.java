/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.Set;

final class GlmnetCli {
    private GlmnetCli() {}

    private static final String HELP = """
            glmnet fit --data MATRIX.tsv[.gz] --family gaussian|binomial --lambdas L1,L2,... --out NEW
            glmnet fit-original --data MATRIX.tsv[.gz] --family gaussian|binomial --out NEW [--lambdas auto|L1,L2,...]
            Fit matrix columns: sample_id, fold, response, then at least two named numeric predictors. Separate fields with tabs.
            Use folds numbered from 1 through K (K >= 3). Encode binomial responses as 0 or 1.
            Fit options: --alpha 0..1 (default 1), --standardize true|false and --intercept true|false (both default true).
            Supply a strictly decreasing lambda grid for native fitting. fit-original defaults to glmnet's automatic path.
            path.tsv contains validation loss, standard error and nonzero count. coefficients.tsv contains full-data fits.
            predictions.tsv contains held-out response-scale predictions. selection.tsv reports lambda.min and lambda.1se.
            glmnet stability-original --data MATRIX.tsv[.gz] --family gaussian|binomial --out NEW [--seed 42 --prior-cv-calls 0 --repeats 10 --alphas 0.1,0.2,...,0.9]
            Stability matrix columns: sample_id, response, then nonnegative predictors. glmnet generates fresh folds for each alpha and repeat.
            --prior-cv-calls N advances N same-size tenfold draws after setting the seed and before the first repeat.
            Original operations accept --rscript PATH. Install R and its glmnet package for fit-original or stability-original.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")
                || args[0].equals("help")) {
            out.print(HELP);
            return 0;
        }
        String op = args[0];
        boolean stability = op.equals("stability-original");
        boolean original = op.equals("fit-original") || stability;
        if (!original && !op.equals("fit")) {
            err.println("FAIL2. Unknown glmnet operation " + op + ". See glmnet --help.");
            return 2;
        }
        try {
            var flags = new HashSet<>(Set.of("data", "family", "out"));
            if (original) flags.add("rscript");
            if (stability) flags.addAll(Set.of("seed", "repeats", "alphas", "prior-cv-calls"));
            else flags.addAll(Set.of("alpha", "lambdas", "standardize", "intercept"));
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), flags);
            return VariantScoreAnalysis.execute("glmnet", op, options, out, err, (dir, manifest, warnings) -> {
                Path path = Path.of(FollowupSupport.required(options, "data"));
                if (!Files.isRegularFile(path))
                    throw new VariantScoreAnalysis.Unavailable("Missing data file " + path + ". Supply the predictor and response matrix");
                var loaded = GlmnetInput.read(path, options, original, stability);
                var d = loaded.data();
                manifest.put("data_sha256", loaded.sha256());
                manifest.put("family", d.family());
                manifest.put("standardize", d.standardize());
                manifest.put("intercept", d.intercept());
                manifest.put("samples", d.x().length);
                manifest.put("predictors", d.featureNames().length);
                manifest.put("loss", d.family().equals("binomial") ? "binomial deviance" : "mean squared error");
                String rscript = options.getOrDefault("rscript", "Rscript");
                if (stability) {
                    int seed = FollowupSupport.integer(options, "seed", 42, 0, Integer.MAX_VALUE);
                    int priorCvCalls = FollowupSupport.integer(options, "prior-cv-calls", 0, 0, Integer.MAX_VALUE);
                    int repeats = FollowupSupport.integer(options, "repeats", 10, 1, Integer.MAX_VALUE);
                    double[] alphas = alphaGrid(options.getOrDefault("alphas", "0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,0.9"));
                    manifest.put("seed", seed);
                    if (priorCvCalls > 0) manifest.put("prior_cv_calls", priorCvCalls);
                    manifest.put("repetitions", repeats);
                    manifest.put("candidate_alphas", Arrays.stream(alphas).boxed().toList());
                    manifest.put("fold_assignment", "new upstream random folds per alpha and repeat");
                    GlmnetOriginal.stability(d, dir, rscript, seed, repeats, alphas, priorCvCalls);
                } else {
                    int folds = Arrays.stream(d.folds()).max().orElseThrow();
                    manifest.put("folds", folds);
                    manifest.put("alpha", d.alpha());
                    manifest.put("lambda_grid", d.lambdas().length == 0 ? "upstream automatic" : options.get("lambdas"));
                    manifest.put("prediction_scale", "response");
                    if (original) {
                        GlmnetOriginal.fit(d, dir, rscript);
                    } else {
                        if (d.x().length < 3L * folds)
                            warnings.add("Fewer than three observations per fold on average. Validation standard errors use individual observations.");
                        if (d.family().equals("binomial") && smallestTrainingClass(d, folds) < 8)
                            warnings.add("A training fold contains fewer than eight observations in one class. Interpret its fit with caution.");
                        GlmnetNative.fit(d, dir);
                    }
                }
                Path messages = dir.resolve("original-warnings.txt");
                if (original && Files.isRegularFile(messages)) warnings.addAll(Files.readAllLines(messages));
            });
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + " See glmnet --help.");
            return 2;
        }
    }

    private static double[] alphaGrid(String text) throws IOException {
        String[] tokens = text.split(",", -1);
        double[] grid = new double[tokens.length];
        var seen = new HashSet<Double>();
        for (int i = 0; i < grid.length; i++) {
            grid[i] = FollowupSupport.finite(tokens[i], "alpha");
            if (grid[i] < 0 || grid[i] > 1 || !seen.add(grid[i] + 0.0))
                throw new IOException("Candidate alphas must be distinct values between zero and one.");
        }
        return grid;
    }

    private static int smallestTrainingClass(GlmnetInput data, int folds) {
        int[] total = new int[2];
        int[][] heldOut = new int[folds][2];
        for (int i = 0; i < data.y().length; i++) {
            int group = (int) data.y()[i];
            total[group]++;
            heldOut[data.folds()[i] - 1][group]++;
        }
        int minimum = Integer.MAX_VALUE;
        for (int[] hold : heldOut) minimum = Math.min(minimum, Math.min(total[0] - hold[0], total[1] - hold[1]));
        return minimum;
    }
}
