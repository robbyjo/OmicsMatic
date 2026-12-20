/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.meta;

import java.util.concurrent.CancellationException;
import jdistlib.ChiSquare;

/**
 * Inverse-variance pooling for one variant following PLINK 1.9 --meta-analysis.
 * The statistical calculation was checked against 1.9/plink_misc.c in
 * chrchang/plink-ng at 665f8a68ffe9f7870c5b1888b2bed44304325aa7 (1.9.0)
 * and ae21c25bf05f660438c03eed2ed69d3bfe09daf4 (1.9.2). Both use the same
 * fixed-effect, DerSimonian-Laird and heterogeneity calculations. Variant
 * matching, QC, allele alignment, output precision and P-value display floors
 * belong to the file interface. The optional weighted-Z analysis is separate.
 */
public final class PlinkMetaAnalysis {
    private PlinkMetaAnalysis() {}

    /**
     * Effects stay on the input coefficient scale. The PLINK report column Q
     * corresponds to qP, while q is Cochran's statistic with studies - 1 df.
     * For a single participant study both models repeat its effect and
     * uncertainty. The four heterogeneity fields are then undefined (NaN).
     */
    public record Result(int studies, double fixedBeta, double fixedSe, double fixedZ, double fixedP,
                         double randomBeta, double randomSe, double randomZ, double randomP,
                         double q, double qP, double iSquaredPct, double tau2) {}

    /**
     * Combine the participating studies in input-file order. Provide finite
     * aligned coefficients (log odds ratios for odds-ratio inputs) and their
     * positive standard errors. Missing studies must be omitted from both
     * arrays. The caller decides whether to include singleton variants.
     *
     * @throws IllegalArgumentException for absent or invalid data
     * @throws ArithmeticException if the calculation loses its numerical range
     * @throws CancellationException if the calling thread is interrupted
     */
    public static Result combine(double[] beta, double[] se) {
        if (beta == null || se == null || beta.length == 0 || beta.length != se.length)
            throw new IllegalArgumentException("Supply equal nonempty arrays of participating effects and standard errors");
        final int k = beta.length;
        double weights = 0, squaredWeights = 0, weightedEffects = 0;
        for (int i = 0; i < k; i++) {
            checkCancellation(i);
            if (!Double.isFinite(beta[i]) || !Double.isFinite(se[i]) || se[i] <= 0)
                throw new IllegalArgumentException("Study " + (i + 1) + " requires a finite beta and positive finite SE");
            if (k == 1) {
                double z = beta[0] / se[0];
                double p = tail(z * z, 1);
                return new Result(1, beta[0], se[0], z, p, beta[0], se[0], z, p,
                        Double.NaN, Double.NaN, Double.NaN, Double.NaN);
            }
            double w = positive(1 / (se[i] * se[i]), "inverse variance");
            weights += w;
            squaredWeights += positive(w * w, "squared inverse variance");
            weightedEffects += product(beta[i], w);
        }
        double fixedVariance = positive(1 / weights, "pooled fixed variance");
        double fixedBeta = product(weightedEffects, fixedVariance);
        double fixedSe = Math.sqrt(fixedVariance);
        double fixedZ = fixedBeta / fixedSe;

        // Use standardized residuals. Subtracting two weighted sums of
        // squares would lose heterogeneity when effects have a common offset.
        double q = 0;
        for (int i = 0; i < k; i++) {
            checkCancellation(i);
            double residual = (beta[i] - fixedBeta) / se[i];
            q += residual * residual;
        }
        int df = k - 1;
        double qP = tail(q, df);
        double excess = q - df;
        double i2 = excess <= 0 ? 0 : Math.min(100, 100 * (excess / q));
        double c = positive(weights - squaredWeights / weights, "heterogeneity denominator");
        double tau2 = excess <= 0 ? 0 : positive(excess / c, "between-study variance");

        double randomWeights = 0, randomEffects = 0;
        for (int i = 0; i < k; i++) {
            checkCancellation(i);
            double weight = positive(1 / (se[i] * se[i] + tau2), "random-effects weight");
            randomWeights += weight;
            randomEffects += product(beta[i], weight);
        }
        double randomVariance = positive(1 / randomWeights, "pooled random variance");
        double randomBeta = product(randomEffects, randomVariance);
        double randomSe = Math.sqrt(randomVariance);
        double randomZ = randomBeta / randomSe;
        return new Result(k, fixedBeta, fixedSe, fixedZ, tail(fixedZ * fixedZ, 1),
                randomBeta, randomSe, randomZ, tail(randomZ * randomZ, 1), q, qP, i2, tau2);
    }

    private static double positive(double value, String name) {
        if (!(value > 0) || !Double.isFinite(value))
            throw new ArithmeticException("PLINK meta-analysis cannot resolve " + name + ". Check the input scales and SEs");
        return value;
    }

    private static double product(double effect, double factor) {
        double value = effect * factor;
        if (!Double.isFinite(value) || (value == 0 && effect != 0))
            throw new ArithmeticException("PLINK weighted effect exceeds numerical range. Check beta and SE scales");
        return value;
    }

    private static double tail(double statistic, int df) {
        if (!Double.isFinite(statistic))
            throw new ArithmeticException("Nonfinite PLINK test statistic. Check the input scales");
        // Evaluate the upper tail directly so small probabilities survive.
        double p = ChiSquare.cumulative(statistic, df, false, false);
        if (!(p >= 0 && p <= 1))
            throw new ArithmeticException("Invalid PLINK chi-square probability");
        return p;
    }

    private static void checkCancellation(int i) {
        if ((i & 1023) == 0 && Thread.currentThread().isInterrupted())
            throw new CancellationException("PLINK meta-analysis interrupted");
    }
}
