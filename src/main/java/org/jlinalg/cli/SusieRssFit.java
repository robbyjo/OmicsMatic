/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.Set;

import static org.jlinalg.cli.FollowupSupport.integer;
import static org.jlinalg.cli.FollowupSupport.number;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Standardized RSS fine-mapping with a known sample size and signed LD. */
final class SusieRssFit {
    private SusieRssFit() {}

    static final String HELP = """
            susie-tools rss-fit --variants STATS.tsv --ld SIGNED.tsv --sample-size N --out NEW
              [--ld-format tsv|plink2] [--missing-z error|zero] [--effects 10]
              [--prior-variance 0.2] [--estimate-prior optim|fixed] [--max-iterations 100]
              [--tol 0.001] [--coverage 0.95] [--min-abs-corr 0.5]
            Native Java fine-mapping following susieR 0.14.2 with unit residual variance.
            Supply variant_id and z, or variant_id, beta and standard_error. Append prior_weight
            for variant-specific priors. Match signed LD and effect alleles in exact variant order.
            Confirm the ancestry, genome build and LD panel. Run rss-diagnostic if in doubt.
            All pairs determine purity. Use sets.tsv member_mass for retained membership.
            Check WARNINGS.md and analysis-status.json. SKIP3 means restore missing inputs.
            FAIL2 means correct the indicated input, LD or convergence problem and retry in a new
            directory. See docs/literature/susie-rss-fit.md for outputs and limitations.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || List.of(args).contains("--help") || args[0].equals("-h")) {
            out.print(HELP);
            return 0;
        }
        try {
            Map<String,String> opts = FollowupSupport.options(args, Set.of("variants", "ld", "ld-format",
                    "missing-z", "sample-size", "effects", "prior-variance", "estimate-prior", "max-iterations",
                    "tol", "coverage", "min-abs-corr", "out"));
            return VariantScoreAnalysis.execute("susie-tools", "rss-fit", opts, out, err,
                    (dir, manifest, warnings) -> analyze(opts, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See susie-tools rss-fit --help.");
            return 2;
        }
    }

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        boolean estimate = switch (opts.getOrDefault("estimate-prior", "optim")) {
            case "optim" -> true;
            case "fixed" -> false;
            default -> throw new IOException("Choose optim or fixed for --estimate-prior");
        };
        var settings = new SusieRssSolver.Settings(number(opts, "sample-size", Double.NaN),
                integer(opts, "effects", 10, 1, 5000), number(opts, "prior-variance", 0.2), estimate,
                number(opts, "tol", 1e-3), integer(opts, "max-iterations", 100, 1, 100000),
                number(opts, "coverage", 0.95), number(opts, "min-abs-corr", 0.5));
        var data = SusieRssInput.forFit(opts, manifest, warnings);
        int p = data.ids().size();
        long bytes = 8L * p * (6L * Math.min(p, settings.effects()) + 8L * p + 64);
        Runtime runtime = Runtime.getRuntime();
        if (bytes > runtime.maxMemory() - (runtime.totalMemory() - runtime.freeMemory()))
            throw new IOException("Insufficient Java heap for the requested RSS fit. Increase -Xmx");
        manifest.put("implementation", "Java RSS, susieR 0.14.2 conventions");
        manifest.put("sample_size", settings.n());
        manifest.put("effects_requested", settings.effects());
        manifest.put("initial_prior_variance", settings.variance());
        manifest.put("estimate_prior", estimate ? "optim" : "fixed");
        manifest.put("residual_variance", 1.0);
        manifest.put("variant_priors", data.priorWeights() == null ? "uniform" : "prior_weight");
        manifest.put("max_iterations", settings.maxIterations());
        manifest.put("tolerance", settings.tol());
        manifest.put("coverage", settings.coverage());
        manifest.put("min_abs_corr", settings.minCorr());
        manifest.put("purity", "all member pairs");
        manifest.put("variants", p);
        var fit = SusieRssSolver.solve(data, settings, warnings);
        manifest.put("iterations", fit.elbo().length);
        manifest.put("minimum_ld_eigenvalue", fit.minEigenvalue());
        manifest.put("effects", fit.effects().length);
        manifest.put("sets", fit.regions().size());
        manifest.put("converged", true);
        write(dir, data, fit);
    }

    private static void write(Path dir, SusieRssInput data, SusieRssSolver.Fit fit) throws IOException {
        try (var pips = output(dir, "pip.tsv", "variant_id", "pip", "posterior_mean");
             var components = output(dir, "effects.tsv", "effect", "V", "lbf");
             var post = output(dir, "posterior.tsv", "effect", "variant_id", "alpha", "mu", "mu2", "lbf_variable");
             var trace = output(dir, "elbo.tsv", "iteration", "elbo");
             var sets = output(dir, "sets.tsv", "set", "effect", "coverage", "min_abs_corr",
                     "mean_abs_corr", "median_abs_corr", "member_mass");
             var members = output(dir, "members.tsv", "set", "effect", "variant_id")) {
            for (int j = 0; j < fit.pip().length; j++)
                pips.printRecord(data.ids().get(j), fit.pip()[j], fit.mean()[j]);
            for (int i = 0; i < fit.elbo().length; i++) trace.printRecord(i + 1, fit.elbo()[i]);
            for (int k = 0; k < fit.effects().length; k++) {
                var e = fit.effects()[k];
                components.printRecord(k + 1, e.variance, e.evidence);
                for (int j = 0; j < e.alpha.length; j++)
                    post.printRecord(k + 1, data.ids().get(j), e.alpha[j], e.mu[j], e.mu2[j], e.lbf[j]);
            }
            int ordinal = 0;
            for (var r : fit.regions()) {
                sets.printRecord(++ordinal, r.index() + 1, r.coverage(), r.minimum(), r.mean(), r.median(), r.mass());
                for (int j : r.members()) members.printRecord(ordinal, r.index() + 1, data.ids().get(j));
            }
        }
    }
}
