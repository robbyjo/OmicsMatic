/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import java.util.List;
import java.util.function.DoubleUnaryOperator;

/** Fixed-reference-bias first-generation likelihood, marginalized over two diploid genotypes. */
final class VerifyBamIdFit {
    private VerifyBamIdFit() {}

    record Fit(double fraction, double fittedNll, double nullNll, boolean informative) {}

    static Fit fit(List<VerifyBamIdSites.Site> sites, int candidate, boolean precise, boolean legacy) {
        boolean chip = candidate >= 0;
        DoubleUnaryOperator objective = fraction -> nll(sites, candidate, fraction, precise);
        double nullValue = objective.applyAsDouble(chip ? 1.0 : 0.0);
        double[] grid = new double[chip ? 20 : 10];
        double bestValue = nullValue;
        double largest = nullValue;
        int best = 0;
        double step = 0.05;
        for (int i = 1; i < grid.length; i++) {
            grid[i] = grid[i - 1] + step;
            double value = objective.applyAsDouble(chip ? 1 - grid[i] : grid[i]);
            largest = Math.max(largest, value);
            if (value < bestValue) {
                bestValue = value;
                best = i;
            }
        }
        if (!Double.isFinite(bestValue) || !Double.isFinite(nullValue)) {
            throw new IllegalArgumentException("Nonfinite mixture likelihood. Use --precise true and check quality scores");
        }
        if (largest - bestValue <= Math.max(1e-11, 64 * Math.ulp(bestValue))) {
            return new Fit(Double.NaN, bestValue, nullValue, false);
        }
        double a, b, c;
        if (best == 0) {
            a = chip ? 1 : 0;
            b = chip ? 1 - step / 2 : step / 2;
            c = chip ? 1 - step : step;
        } else if (best + 1 == grid.length) {
            a = chip ? 0 : 0.5;
            c = chip ? 1 - grid[best] : grid[best];
            b = chip ? c / 2 : legacy ? (0.5 - c) / 2 : (0.5 + c) / 2;
        } else {
            a = chip ? 1 - grid[best - 1] : grid[best - 1];
            b = chip ? 1 - grid[best] : grid[best];
            c = chip ? 1 - grid[best + 1] : grid[best + 1];
        }
        double optimum = AngsdXBrent.bracketed(objective, a, b, c, objective.applyAsDouble(b),
                0.0001, 3e-10, 0.38196601, 200);
        return new Fit(chip ? 1 - optimum : optimum, objective.applyAsDouble(optimum), nullValue, true);
    }

    private static double nll(List<VerifyBamIdSites.Site> sites, int candidate, double firstFraction, boolean precise) {
        // Every read at a site contributes to each of nine ordered genotype pairs. Quality
        // only has 94 representable values, so compute these emission probabilities once per fit step.
        double[][] emission = new double[3 * 94][9];
        for (int q = 0; q < 94; q++) {
            double error = Math.pow(10, -q / 10.0);
            for (int first = 0; first < 3; first++) {
                for (int second = 0; second < 3; second++) {
                    double ref = firstFraction * (1 - 0.5 * first) + (1 - firstFraction) * (1 - 0.5 * second);
                    double alt = firstFraction * (0.5 * first) + (1 - firstFraction) * (0.5 * second);
                    for (int base = 0; base < 3; base++) {
                        double p = ref * (base == 0 ? 1 - error : error / 3)
                                + alt * (base == 1 ? 1 - error : error / 3);
                        emission[base * 94 + q][3 * first + second] = precise ? Math.log(p) : p;
                    }
                }
            }
        }
        double total = 0;
        double[] pair = new double[9];
        for (VerifyBamIdSites.Site site : sites) {
            if (site.depth == 0) continue;
            Arrays.fill(pair, precise ? 0.0 : 1.0);
            for (int j = 0; j < site.depth; j++) {
                double[] prob = emission[site.bases[j]];
                if (precise) {
                    for (int k = 0; k < 9; k++) pair[k] += prob[k];
                } else {
                    for (int k = 0; k < 9; k++) pair[k] *= prob[k];
                }
            }
            double scale = 0;
            if (precise) {
                scale = pair[0];
                for (int k = 1; k < 9; k++) scale = Math.max(scale, pair[k]);
            }
            int known = candidate < 0 ? -1 : site.genotypes[candidate];
            double p = 0;
            for (int first = 0; first < 3; first++) {
                double prior = known < 0 ? site.hwe[first] : first == known ? 0.999 : 0.0005;
                for (int second = 0; second < 3; second++) {
                    double lk = pair[3 * first + second];
                    p += (precise ? Math.exp(lk - scale) : lk) * prior * site.hwe[second];
                }
            }
            total -= Math.log(p) + scale;
        }
        return total;
    }
}
