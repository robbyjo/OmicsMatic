/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import jdistlib.Normal;
import org.jlinalg.cli.RegenieFirth.Fit;
import static org.jlinalg.cli.FollowupSupport.*;

/** REGENIE additive case-control step 2. One weighted null design per chromosome. */
final class RegenieBt {
    record Result(double beta, double se, double chisq, double logP, double scoreLogP,
                  String method, String reason) {
        static Result skip(String reason) {
            return new Result(0, 0, 0, 0, 0, "", reason);
        }
    }

    private final double[] y;
    private final double[][] x;
    private final String correction;
    private final double threshold;
    private final boolean back, carriers, preciseProjection;
    private int chromosome;
    private Fit nullFit;
    private double[] fixed;
    private long corrected, failed, restricted;

    RegenieBt(Map<String,String> options, RegenieQtData data, List<double[]> basis,
              Map<String,Object> manifest, List<String> warnings) throws IOException {
        this(options, data.y(), basis, manifest, warnings);
    }

    RegenieBt(Map<String,String> options, double[] response, List<double[]> basis,
              Map<String,Object> manifest, List<String> warnings) throws IOException {
        preciseProjection = "bgen".equals(options.get("format"))
                || "bt-java".equals(options.get("method")) && !"additive".equals(options.getOrDefault("test", "additive"));
        y = response;
        x = basis.toArray(double[][]::new);
        int cases = 0;
        for (double value : y) {
            if (value == 1) cases++;
            else if (value != 0) throw new IOException("Check binary coding");
        }
        if (cases == 0 || cases == y.length) throw new IOException("Require cases and controls after exclusions");
        correction = options.getOrDefault("correction", "none");
        if (!Set.of("none", "firth", "firth-approx").contains(correction))
            throw new IOException("Choose --correction none, firth or firth-approx. Use the original adapter for SPA");
        if (correction.equals("none") && (options.containsKey("p-threshold") || options.containsKey("firth-se")))
            throw new IOException("Select a Firth correction to use --p-threshold or --firth-se");
        if (!correction.equals("firth-approx") && options.containsKey("approx-carriers"))
            throw new IOException("--approx-carriers requires --correction firth-approx");
        carriers = bool(options, "approx-carriers", false);
        back = bool(options, "firth-se", false);
        if (!correction.equals("none")) {
            double cutoff = number(options, "p-threshold", -1);
            if (!(cutoff >= 10 * Double.MIN_NORMAL && cutoff <= 1 - 1e-6))
                throw new IOException("Supply --p-threshold between 10 times the smallest normal double and 0.999999");
            threshold = -Math.log10(cutoff);
            manifest.put("p_threshold", cutoff);
        } else threshold = Double.POSITIVE_INFINITY;
        manifest.put("cases", cases);
        manifest.put("controls", y.length - cases);
        manifest.put("correction", correction);
        manifest.put("back_correct_se", back);
        manifest.put("approx_carriers", carriers);
        manifest.put("design_rank", x.length);
        manifest.put("binary_coding", options.containsKey("model") ? "from sealed model"
                : options.getOrDefault("binary-coding", "0/1"));
        if (!correction.equals("none"))
            warnings.add("FIRTH. Java uses a tighter convergence criterion than upstream releases."
                    + " Verify borderline calls and report the fitted method, threshold and SE convention.");
        if (correction.equals("none"))
            warnings.add("SCORE ONLY. Check imbalance and low-count variants before using uncorrected estimates."
                    + " Request Firth correction explicitly where required.");
        if (correction.equals("firth-approx"))
            warnings.add("APPROXIMATE FIRTH. Using " + (carriers ? "carrier restriction for sparse MAC below 50."
                    : "all samples, including below MAC 50.") + " Check the original REGENIE version and settings.");
    }

    private static double logP(double z) {
        return Math.max(0, -(Math.log(2) + Normal.cumulative(-Math.abs(z), 0, 1, true, true)) / Math.log(10));
    }

    Result test(int chr, double[] prediction, double[] g, long mac, boolean flip) throws IOException {
        return test(chr, prediction, g, (double) mac, flip);
    }

    // Non-PAR male heterozygotes contribute one half to the allele count.
    Result test(int chr, double[] prediction, double[] g, double mac, boolean flip) throws IOException {
        return test(chr, prediction, g, mac, flip, null, null);
    }

    // In a batch REGENIE decides sparsity on the union before applying trait masks.
    Result test(int chr, double[] prediction, double[] g, double mac, boolean flip, Boolean unionSparse,
                RegenieMultiBt.Missing missing)
            throws IOException {
        if (chromosome != chr) {
            // Tighten the unpenalized null fit for low-variance imputed dosages.
            nullFit = RegenieFirth.fit(y, x, prediction, new double[x.length], x.length, false,
                    preciseProjection ? 1e-12 : 1e-9);
            fixed = null;
            chromosome = chr;
        }
        // Residualize the coded marker in the null logistic metric, preserving
        // the original requested allele for the reported frequency and effect.
        double[] coef = new double[x.length], w = nullFit.weight();
        int nonzero = 0;
        for (int i = 0; i < y.length; i++) {
            if (flip) g[i] = 2 - g[i];
            if (g[i] != 0) nonzero++;
            double weighted = w[i] * g[i];
            for (int j = 0; j < x.length; j++) coef[j] += weighted * x[j][i];
        }
        nullFit.solve(coef);
        boolean sparse = unionSparse == null ? nonzero <= y.length / 2 : unionSparse;
        boolean restrict = carriers && sparse && mac < 50;
        double score = 0, info = 0;
        for (int i = 0; i < y.length; i++) {
            double raw = g[i], residual = raw;
            for (int j = 0; j < x.length; j++) residual -= coef[j] * x[j][i];
            info += w[i] * residual * residual;
            // With fractional dosages a small residual null score can change a sparse
            // marker statistic. Project directly for BGEN and non-additive markers.
            score += (sparse && !preciseProjection ? raw : residual) * (y[i] - nullFit.probability()[i]);
            if (correction.equals("firth-approx")) g[i] = restrict && raw <= 1e-4 ? 0 : residual;
        }
        if (info < 1e-12) return Result.skip("NO_RESIDUAL_VARIANCE");
        double z = score / Math.sqrt(info);
        double initial = logP(z), sign = flip ? -1 : 1;
        if (!Double.isFinite(initial) || !Double.isFinite(z*z) || !Double.isFinite(info))
            throw new IOException("Invalid binary score. Check design and predictions for chromosome " + chr);
        if (initial <= threshold)
            return new Result(sign * score / info, 1 / Math.sqrt(info), z*z, initial, initial, "SCORE", null);

        boolean approximate = correction.equals("firth-approx");
        if (approximate && fixed == null)
            fixed = RegenieFirth.penalized(y, x, prediction, nullFit.beta(), x.length,
                    missing == null ? null : missing.covariates()).eta();
        if (restrict) restricted++;
        try {
            Fit reduced, alternative;
            if (approximate) {
                // A zero marker outside the carrier subset contributes the same constant
                // to both likelihoods and nothing to either determinant.
                double[][] marker = {g};
                reduced = RegenieFirth.evaluate(y, marker, fixed, new double[1], true);
                alternative = RegenieFirth.fit(y, marker, fixed, reduced.beta(), 1, true);
            } else {
                double[][] full = Arrays.copyOf(x, x.length + 1);
                full[x.length] = g;
                double[][] extra = missing == null ? null : missing.withMarker(flip);
                reduced = RegenieFirth.penalized(y, full, prediction, nullFit.beta(), x.length, extra);
                alternative = RegenieFirth.penalized(y, full, prediction, reduced.beta(), full.length, extra);
            }
            double chi = 2 * (alternative.likelihood() - reduced.likelihood());
            if (chi < -1e-9) throw new IOException("Negative likelihood ratio");
            chi = Math.max(0, chi);
            double beta = sign * alternative.beta()[alternative.beta().length - 1];
            double se = back && chi > 0 ? Math.abs(beta) / Math.sqrt(chi) : alternative.lastSe();
            double correctedLogP = logP(Math.sqrt(chi));
            if (!Double.isFinite(beta) || !Double.isFinite(se) || !(se > 0) || !Double.isFinite(correctedLogP))
                throw new IOException("Invalid penalized estimate");
            corrected++;
            return new Result(beta, se, chi, correctedLogP, initial, approximate ? "FIRTH_APPROX" : "FIRTH", null);
        } catch (IOException problem) {
            failed++;
            return Result.skip("FIRTH_FAILED " + problem.getMessage());
        }
    }

    void finish(Map<String,Object> manifest, List<String> warnings) {
        manifest.put("firth_corrected", corrected);
        manifest.put("firth_failed", failed);
        manifest.put("carrier_restricted_attempts", restricted);
        if (failed > 0)
            warnings.add("FIRTH FAILED for " + failed + " markers. Do not substitute uncorrected scores."
                    + " Review excluded.tsv, genotype counts and covariates. Check with the original runtime.");
    }
}
