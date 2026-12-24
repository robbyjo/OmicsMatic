/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Full-fit coefficients and study-specific estimates have different denominators. */
final class LdscTauStatistics {
    private LdscTauStatistics() {}

    // Shift before updating the mean. Subtracting rounded raw moments loses small variances.
    static final class Moments {
        private final double[] origin, mean, ss;
        long n;
        Moments(int k) {
            origin = new double[k];
            mean = new double[k];
            ss = new double[k];
        }
        void add(double[] x, int[] keep) {
            n++;
            for (int i = 0; i < keep.length; i++) {
                double v = x[keep[i]];
                if (n == 1) origin[i] = v;
                v -= origin[i];
                double d = v - mean[i];
                mean[i] += d/n;
                ss[i] += d*(v - mean[i]);
            }
        }
        double sumSquares(int i) throws IOException {
            if (ss[i] < 0 || !Double.isFinite(ss[i])) throw new IOException("Invalid annotation moment in column " + (i+1));
            return ss[i];
        }
    }

    record Reference(long rows, long minPerChr, int chromosomes, boolean common, double[] eligibleSd,
                     double[] withinSd) {}

    static Reference reference(Moments eligible, Moments[] chromosomes, int k, boolean common) throws IOException {
        int parts = 0;
        long rows = 0, min = Long.MAX_VALUE;
        double[] pooled = new double[k], sd = new double[k];
        for (var part : chromosomes) {
            if (part == null) continue;
            parts++;
            min = Math.min(min, part.n);
            rows += part.n;
            for (int j = 0; j < k; j++) pooled[j] += part.sumSquares(j);
        }
        for (int j = 0; j < k; j++) {
            sd[j] = Math.sqrt(eligible.sumSquares(j)/eligible.n);
            if (!Double.isFinite(pooled[j])) throw new IOException("Within-chromosome variance overflow");
            pooled[j] = rows == parts ? Double.NaN : Math.sqrt(pooled[j]/(rows-parts));
        }
        return new Reference(rows, min, parts, common, sd, pooled);
    }

    static void write(Path dir, LdscStratifiedReference ref, LdscStratifiedPanels.Model model,
                      String trait, List<String> warnings) throws IOException {
        var fit = model.fit();
        var a = ref.annotations();
        var moments = a.moments();
        double h2 = fit.totalH2();
        var est = fit.estimates();
        var cov = fit.covariance();
        var ratioCov = fit.proportionCovariance();
        boolean positiveDeletes = true;
        for (double[] delete : fit.deleteValues()) {
            double h = 0;
            for (int j = 0; j < fit.annotations(); j++) h += delete[j] * ref.counts()[j];
            if (!(h > 0)) positiveDeletes = false;
        }
        if (h2 <= 0) warnings.add(trait + ". NONPOSITIVE_H2. Standardized coefficients unavailable. Check the observed total and model.");
        else if (!positiveDeletes) warnings.add(trait + ". A delete estimate of total h2 is nonpositive. Ratio SE unavailable. Review deletes.tsv.");
        try (var tab = output(dir, "tau-star.tsv", "trait","annotation","universe","sd","observed_h2","coefficient",
                "coefficient_se","tau_star","se_fixed","se_ratio","status","frequency","rows","chromosomes",
                "min_per_chromosome","sd_within_all","blocks")) {
            for (int j = 0; j < fit.annotations(); j++) {
                double sd = moments.eligibleSd()[j];
                String state = sd == 0 ? "CONSTANT" : h2 <= 0 ? "NONPOSITIVE_H2" : "OK";
                double factor = sd * a.universe() / h2;
                double coefficientSe = Math.sqrt(cov[j][j]);
                double tau = est[j]*factor, fixed = coefficientSe*factor;
                // Jackknife of M_j * tau_j(-b) / h2(-b), with fixed annotation moments.
                double ratio = sd * a.universe() / Math.abs(ref.counts()[j]) * Math.sqrt(ratioCov[j][j]);
                boolean ok = state.equals("OK");
                if (ok && !(Double.isFinite(tau) && Double.isFinite(fixed) && (!positiveDeletes || Double.isFinite(ratio))))
                    throw new IOException("Nonfinite standardized effect. Check the annotation scale and heritability");
                double within = moments.withinSd()[j];
                tab.printRecord(trait, ref.names().get(j), a.universe(), sd, h2, est[j], coefficientSe,
                        ok ? tau : "NA", ok ? fixed : "NA", ok && positiveDeletes ? ratio : "NA", state,
                        moments.common() ? "common" : "all", moments.rows(), moments.chromosomes(),
                        moments.minPerChr(), Double.isFinite(within) ? within : "NA", fit.blocks());
            }
        }
    }

    record Estimate(double mean, double se, double z, LdscAnnotations.Value two, LdscAnnotations.Value positive) {}

    /** P092 4.1post_process.R uses the mean of exactly 200 deletes, holding printed h2 fixed. */
    static Estimate study(double[] deletes, long reference, double sd, double h2) throws IOException {
        if (deletes.length != 200 || reference <= 0 || !(sd > 0 && h2 > 0 && Double.isFinite(sd) && Double.isFinite(h2)))
            throw new IOException("P092 requires 200 deletes, positive reference size, within-chromosome SD and observed h2");
        double factor = sd * reference / h2;
        double[] scaled = Arrays.stream(deletes).map(x -> x * factor).toArray();
        double mean = Arrays.stream(scaled).average().orElseThrow();
        double se = Math.sqrt(199.0/200 * Arrays.stream(scaled).map(x -> (x-mean)*(x-mean)).sum());
        if (!(se > 0 && Double.isFinite(se) && Double.isFinite(mean)))
            throw new IOException("Invalid P092 jackknife uncertainty. Check delete values, h2 and scale");
        double z = mean / se;
        var upper = LdscAnnotations.Value.normal(z);
        var tail = LdscAnnotations.Value.normal(Math.abs(z));
        var two = new LdscAnnotations.Value(z, Math.min(1, 2*tail.p()), Math.min(0, Math.log(2)+tail.logP()));
        return new Estimate(mean, se, z, two, upper);
    }
}
