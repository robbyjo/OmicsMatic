/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import java.util.TreeMap;
import org.jlinalg.genetics.MtagScipy121NormalTail;
import org.jlinalg.omics.CellexStatistics;

/**
 * Independent implementation of the numerical estimator in OncodriveCLUSTL 1.1.3,
 * utils/analyticalpval.py. The caller supplies the 1,000 samples in permutation order.
 * The bandwidth search uses absolute widths. SciPy then interprets the winning
 * width as a multiple of the sample standard deviation.
 */
final class OncodriveClustlKde {
    private static final int SIZE = 1000;
    private static final int FOLDS = 5;
    // NumPy logspace(-1, 0, 10), in grid search tie-breaking order.
    private static final double[] GRID = {
        0.1, 0.1291549665014884, 0.16681005372000587, 0.21544346900318834,
        0.2782559402207124, 0.35938136638046275, 0.46415888336127786,
        0.5994842503189409, 0.774263682681127, 1.0
    };

    private final double[] centers;
    private final int[] frequency;
    private final double factor;
    private final double sigma;

    OncodriveClustlKde(double[] scores) {
        if (scores == null || scores.length != SIZE)
            throw new IllegalArgumentException("OncodriveCLUSTL requires exactly 1,000 simulated scores");
        double[] sample = scores.clone();
        double total = 0;
        for (double x : sample) {
            if (!Double.isFinite(x)) throw new IllegalArgumentException("Nonfinite simulated score");
            total += x;
        }
        if (total == 0) {
            Arrays.fill(sample, 0.0);
            sample[SIZE - 1] = 1.0;
        }
        double variance = variance(sample);
        if (variance == 0) {
            // The original retries a singular fit once with a perturbation in the last fold.
            sample[SIZE - 1] += 1e-14;
            variance = variance(sample);
        }
        if (!(variance > 0) || !Double.isFinite(variance))
            throw new IllegalArgumentException("OncodriveCLUSTL KDE covariance is singular or nonfinite after fitting");

        // Group repeats only after assigning the original, contiguous validation folds.
        var grouped = new TreeMap<Double, int[]>();
        for (int i = 0; i < SIZE; i++) {
            int[] counts = grouped.computeIfAbsent(sample[i], k -> new int[FOLDS]);
            counts[i / (SIZE / FOLDS)]++;
        }
        centers = new double[grouped.size()];
        frequency = new int[grouped.size()];
        int[][] heldOut = new int[grouped.size()][];
        int i = 0;
        for (var entry : grouped.entrySet()) {
            centers[i] = entry.getKey();
            heldOut[i] = entry.getValue();
            for (int count : heldOut[i]) frequency[i] += count;
            i++;
        }
        factor = select(heldOut);
        sigma = Math.sqrt(variance * (factor * factor));
        if (!(sigma > 0) || !Double.isFinite(sigma))
            throw new IllegalArgumentException("OncodriveCLUSTL KDE scale is outside floating-point range");
    }

    private static double variance(double[] x) {
        // Equal-weight, unbiased covariance. Center first to preserve the singular retry.
        double[] work = new double[SIZE];
        for (int i = 0; i < SIZE; i++) work[i] = x[i] - x[0];
        double mean = CellexStatistics.numpySum(work, false) / SIZE;
        for (int i = 0; i < SIZE; i++) {
            double d = work[i] - mean;
            work[i] = d * d;
        }
        return CellexStatistics.numpySum(work, false) / (SIZE - 1);
    }

    double bandwidth() {
        return factor;
    }

    /** Five-fold Gaussian log likelihood, dropping only constants common to all candidates. */
    private double select(int[][] heldOut) {
        double[] objective = new double[GRID.length];
        double[] inverse = new double[GRID.length];
        double[] mass = new double[GRID.length];
        double[] distance = new double[centers.length];
        for (int k = 0; k < GRID.length; k++) {
            inverse[k] = 0.5 / (GRID[k] * GRID[k]);
            objective[k] = -SIZE * Math.log(GRID[k]);
        }
        for (int i = 0; i < centers.length; i++) {
            for (int j = 0; j < centers.length; j++) {
                double d = centers[i] - centers[j];
                distance[j] = d * d;
            }
            for (int fold = 0; fold < FOLDS; fold++) {
                int weight = heldOut[i][fold];
                if (weight == 0) continue;
                // Shift by the nearest training observation to avoid zero likelihood for
                // held-out extremes, even if the direct Gaussian density underflows.
                double nearest = Double.POSITIVE_INFINITY;
                for (int j = 0; j < centers.length; j++)
                    if (frequency[j] > heldOut[j][fold]) nearest = Math.min(nearest, distance[j]);
                Arrays.fill(mass, 0);
                for (int j = 0; j < centers.length; j++) {
                    int train = frequency[j] - heldOut[j][fold];
                    if (train == 0) continue;
                    double residual = distance[j] - nearest;
                    for (int k = GRID.length - 1; k >= 0; k--) {
                        double exponent = residual * inverse[k];
                        // Even 800 such terms together are below half an ulp of mass >= 1.
                        if (exponent > 45) break;
                        mass[k] += train * Math.exp(-exponent);
                    }
                }
                for (int k = 0; k < GRID.length; k++)
                    objective[k] += weight * (Math.log(mass[k]) - nearest * inverse[k]);
            }
        }
        int best = 0;
        for (int k = 1; k < GRID.length; k++)
            if (objective[k] > objective[best]) best = k;
        if (!Double.isFinite(objective[best]))
            throw new IllegalArgumentException("OncodriveCLUSTL cross-validation has no finite score");
        return GRID[best];
    }

    double tail(double observed) {
        if (!Double.isFinite(observed)) throw new IllegalArgumentException("Nonfinite observed score");
        double value = integral(observed);
        if (value > 0) return value;
        // Follow the source's 100 bisections and retain the last strictly positive integral.
        double lo = 0, hi = observed;
        for (int step = 0; step < 100; step++) {
            double mid = lo + (hi - lo) / 2;
            double trial = integral(mid);
            if (trial > 0) {
                lo = mid;
                value = trial;
            } else {
                hi = mid;
            }
        }
        if (!(value > 0))
            throw new IllegalArgumentException("No positive OncodriveCLUSTL tail in 100 bisections");
        return value;
    }

    private double integral(double lower) {
        double sum = 0, correction = 0;
        for (int i = 0; i < centers.length; i++) {
            double z = (lower - centers[i]) / sigma;
            // SciPy integrate_box_1d subtracts ndtr(z) from 1. This rounding to zero
            // determines when the original finite-resolution search starts.
            double small = Double.isInfinite(z) ? 0 : MtagScipy121NormalTail.twoSidedP(z) * 0.5;
            double cdf = z < 0 ? small : 1 - small;
            double term = frequency[i] * (0.001 * (1 - cdf)) - correction;
            double next = sum + term;
            correction = (next - sum) - term;
            sum = next;
        }
        return sum;
    }
}
