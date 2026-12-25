/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.coloc.ColocOptions;
import org.jlinalg.coloc.ColocSusieInput;
import org.jlinalg.coloc.ColocSusiePairs;

import static org.jlinalg.cli.ColocSignalPlan.*;
import static org.jlinalg.cli.ColocSignalsCli.*;

/** Fine-map immutable trait snapshots once, retaining only credible-effect BF rows between jobs. */
final class ColocSignalSusie {
    private ColocSignalSusie() {}

    private record Fitted(ColocSusieInput input, List<SusieRssSolver.Region> sets, int iterations,
                          double minimumEigenvalue, List<String> warnings) {}

    private static Fitted fit(Trait trait, Options cfg, Path tmp, Map<Path,String> files) throws IOException {
        var summary = ColocSignalNative.load(trait, tmp.resolve(files.get(trait.stats())));
        if (!summary.usesEffectEstimates())
            throw new IOException("SuSiE requires SNP beta varbeta. Supply signed effects and positive variances");
        var ids = summary.variants();
        int p = ids.size();
        if (p > SusieRssInput.MAX_VARIANTS)
            throw new IOException("RSS fits support at most " + SusieRssInput.MAX_VARIANTS + " SNPs per locus");
        if (trait.ld().getFileName().toString().toLowerCase(Locale.ROOT)
                .matches("(?:.*\\.)?(?:vcor2|r2|r\\^2)(?:\\..*)?"))
            throw new IOException("Squared LD loses allele direction. Supply signed unphased correlations");
        double[] z = summary.beta(), variance = summary.variance();
        for (int i = 0; i < p; i++) z[i] /= Math.sqrt(variance[i]);
        long bytes = 8L * p * (8L * Math.min(p, cfg.effects()) + 10L * p + 64) + 8_388_608L;
        Runtime runtime = Runtime.getRuntime();
        if (bytes > runtime.maxMemory() - (runtime.totalMemory() - runtime.freeMemory()))
            throw new IOException("Insufficient heap for the complete signed LD model. Increase -Xmx");
        var warnings = new ArrayList<String>();
        double[][] matrix = SusieRssInput.colocLd(tmp.resolve(files.get(trait.ld())), ids, warnings);
        var input = new SusieRssInput(ids, z, matrix, new boolean[p]);
        var settings = new SusieRssSolver.Settings(trait.n(), cfg.effects(), .2, true, .001,
                cfg.iterations(), cfg.coverage(), cfg.purity());
        var model = SusieRssSolver.solve(input, settings, warnings);
        int count = model.regions().size();
        double[] bf = new double[count * p];
        int[] effects = new int[count];
        for (int k = 0; k < count; k++) {
            // Credible sets are purity ordered. The corresponding IBSS effects need
            // not be consecutive or ordered, and the entire BF row is required.
            int effect = model.regions().get(k).index();
            effects[k] = effect;
            System.arraycopy(model.effects()[effect].lbf, 0, bf, k * p, p);
        }
        return new Fitted(new ColocSusieInput(ids, bf, effects), model.regions(), model.elbo().length,
                model.minEigenvalue(), warnings);
    }

    private static void recordFit(Trait trait, Fitted fitted, Writer sets, Writer fits, Writer notes)
            throws IOException {
        var input = fitted.input();
        fits.write(row(trait.id(), input.variants(), fitted.iterations(), fitted.minimumEigenvalue(), input.signals()));
        for (var set : fitted.sets()) {
            for (int snp : set.members())
                sets.write(row(trait.id(), set.index() + 1, set.minimum(), set.mass(), input.variantNames().get(snp)));
        }
        for (String message : fitted.warnings())
            notes.write("* " + trait.id() + ". " + clean(message)
                    .replace("member_mass in sets.tsv", "coverage in susie-sets.tsv")
                    .replace("Review elbo.tsv", "Run susie-tools rss-fit to review elbo.tsv") + "\n");
    }

    static void run(Options cfg, List<Job> jobs, Set<String> skipped, Map<Path,String> files, Path tmp, Path dir)
            throws IOException {
        var options = new ColocOptions(cfg.p1(), cfg.p2(), cfg.p12(), cfg.overlap(), true, null, null);
        var cache = new HashMap<Trait,ColocSusieInput>();
        var failures = new HashMap<Trait,String>();
        var last = new HashMap<Trait,Job>();
        for (Job job : jobs) if (!skipped.contains(job.comparison())) {
            last.put(job.first(), job);
            last.put(job.second(), job);
        }
        Files.writeString(dir.resolve("runtime.tsv"), "engine\tjava\tmethod\tcoloc_reference\tsusieR_reference\n"
                + row("native",Runtime.version(),"susie","6.0.3","0.14.2"));
        try (var status = Files.newBufferedWriter(tmp.resolve("status.tsv"));
             var post = Files.newBufferedWriter(tmp.resolve("post.tsv"));
             var snps = Files.newBufferedWriter(tmp.resolve("snps.tsv"));
             var sets = Files.newBufferedWriter(tmp.resolve("sets.tsv"));
             var fits = Files.newBufferedWriter(dir.resolve("susie-fits.tsv"));
             var overlap = Files.newBufferedWriter(dir.resolve("susie-overlap.tsv"));
             var notes = Files.newBufferedWriter(tmp.resolve("warnings.txt"))) {
            status.write("comparison\tstatus\tdetail\n");
            post.write("comparison\tsignal1\tsignal2\tnsnps\th0\th1\th2\th3\th4\n");
            snps.write("comparison\tsignal1\tsignal2\tSNP\tposterior\n");
            sets.write("trait\tsignal\tpurity\tcoverage\tSNP\n");
            fits.write("trait\tvariants\titerations\tminimum_ld_eigenvalue\tcredible_sets\n");
            overlap.write("comparison\tsignal1\tsignal2\toverlap1\toverlap2\n");
            for (Job job : jobs) {
                String key = job.comparison();
                if (skipped.contains(key)) continue;
                var traits = List.of(job.first(), job.second());
                var errors = new ArrayList<String>();
                for (Trait t : traits) {
                    if (!cache.containsKey(t) && !failures.containsKey(t)) {
                        Fitted value;
                        try {
                            value = fit(t, cfg, tmp, files);
                        } catch (IllegalArgumentException | IOException | org.apache.commons.math3.exception.MathIllegalStateException e) {
                            failures.put(t, "Check trait " + t.id() + ". " + message(e));
                            errors.add(failures.get(t));
                            continue;
                        }
                        recordFit(t, value, sets, fits, notes);
                        cache.put(t, value.input());
                    }
                    if (failures.containsKey(t)) errors.add(failures.get(t));
                }
                var a = cache.get(job.first());
                var b = cache.get(job.second());
                for (Trait t : traits) if (last.get(t) == job) cache.remove(t);
                if (!errors.isEmpty()) {
                    status.write(row(key, "FAIL2", String.join(" ", errors)));
                    continue;
                }
                ColocSusiePairs.Result result;
                try {
                    result = cfg.priorMode().equals("exclusive")
                            ? ColocSusiePairs.analyzeExclusive(a, b, options)
                            : ColocSusiePairs.analyze(a, b, options);
                } catch (IllegalArgumentException e) {
                    status.write(row(key, "FAIL2", message(e)));
                    continue;
                }
                if (result.pairs().isEmpty()) {
                    status.write(row(key, "NO_RESULT", result.trimmed() > 0
                            ? "No pairs met the posterior overlap requirement" : "No credible set in one or both traits"));
                    continue;
                }
                if (result.trimmed() > 0)
                    notes.write("* " + key + ". Posterior overlap removed " + result.trimmed()
                            + " signal pairs. Maxima cover eligible pairs only. Review coverage and shared IDs.\n");
                int zeros = 0;
                for (var pair : result.pairs()) {
                    int x = pair.firstEffect() + 1, y = pair.secondEffect() + 1;
                    double[] h = pair.hypotheses();
                    if (h[3] == 0) zeros++;
                    post.write(row(key, x, y, result.variants().size(), h[0], h[1], h[2], h[3], h[4]));
                    overlap.write(row(key, x, y, pair.firstOverlap(), pair.secondOverlap()));
                    for (int i = 0; i < result.variants().size(); i++)
                        snps.write(row(key, x, y, result.variants().get(i), pair.conditional()[i]));
                }
                if (zeros > 0) notes.write("* " + key + ". H3 rounded to zero for " + zeros
                        + " signal pairs. Check the original model before interpreting posterior odds.\n");
                status.write(row(key, "OK", "-"));
            }
        }
    }
}
