/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.util.Arrays;
import java.util.SplittableRandom;
import jdistlib.NegBinomial;

/**
 * DESeq2 regularized log for raw integer counts and per-gene fitted dispersions.
 * The ridge fit uses the special structure of the intercept plus one column per
 * library. No sample-by-sample matrix factorization is necessary.
 */
public final class Deseq2Rlog {
    private static final double LN2 = Math.log(2);
    private static final double Z975 = 1.959963984540054;
    private static final double INTERCEPT_PENALTY = 1e-6 / (LN2 * LN2);
    private static final int LIMIT = 100;

    private Deseq2Rlog() {}

    /** Caller-owned outputs. Zero iterations means that the row was omitted and filled with zeros. */
    public record Result(double[][] values, double[] intercept, double betaPriorVar,
                         int[] iterations, boolean sparse) {}

    /**
     * @param counts rows of genes, columns of samples
     * @param sizeFactors positive sample normalization factors
     * @param dispersions fitted dispersion at each gene's mean, optionally NaN for omitted genes
     * @param intercept fixed log2 intercepts or null to fit them. Negative infinity omits a gene.
     * @param betaPriorVar positive prior variance or null to estimate it
     * @return regularized log2 expression, fitted or supplied intercepts, prior and diagnostics
     */
    public static Result transform(int[][] counts, double[] sizeFactors, double[] dispersions,
                                   double[] intercept, Double betaPriorVar) {
        if (sizeFactors == null) throw new IllegalArgumentException("Supply size factors");
        return transform(counts, sizeFactors, null, dispersions, intercept, betaPriorVar);
    }

    /** Like transform, but with a positive normalization factor for each gene and sample. */
    public static Result transformWithOffsets(int[][] counts, double[][] normalizationFactors,
                                              double[] dispersions, double[] intercept, Double betaPriorVar) {
        if (normalizationFactors == null || counts == null || normalizationFactors.length != counts.length)
            throw new IllegalArgumentException("Check normalization matrix dimensions");
        return transform(counts, null, normalizationFactors, dispersions, intercept, betaPriorVar);
    }

    private static Result transform(int[][] y, double[] sf, double[][] factors, double[] dispersion,
                                    double[] frozen, Double prior) {
        if (y == null || y.length == 0 || y[0] == null || y[0].length == 0
                || dispersion == null || dispersion.length != y.length
                || frozen != null && frozen.length != y.length)
            throw new IllegalArgumentException("Check counts, dispersion and intercept dimensions");
        int m = y.length, n = y[0].length;
        double[] means = new double[m];
        double[] baseline = new double[m];
        int eligible = 0, dominated = 0, active = 0;
        for (int i = 0; i < m; i++) {
            double[] norm = sf == null ? factors[i] : sf;
            if (y[i] == null || y[i].length != n || norm == null || norm.length != n)
                throw new IllegalArgumentException("Inconsistent width at row " + (i+1));
            double sum = 0, correction = 0, maximum = 0;
            for (int j = 0; j < n; j++) {
                if (y[i][j] < 0) throw new IllegalArgumentException("Negative count at row " + (i+1));
                positive(norm[j],"normalization factor");
                double x = y[i][j] / norm[j];
                maximum = Math.max(maximum, x);
                double add = x - correction, next = sum + add;
                correction = (next - sum) - add;
                sum = next;
            }
            if (!Double.isFinite(sum)) throw new IllegalArgumentException("Nonfinite normalized sum");
            means[i] = sum / n;
            if (sum > 100) {
                eligible++;
                if (maximum / sum > 0.9) dominated++;
            }
            if (frozen != null && !Double.isFinite(frozen[i]) && frozen[i] != Double.NEGATIVE_INFINITY)
                throw new IllegalArgumentException("Use a finite fixed intercept or -Inf at row " + (i+1));
            boolean omit = frozen == null ? sum == 0 : frozen[i] == Double.NEGATIVE_INFINITY;
            if (!omit || !Double.isNaN(dispersion[i])) positive(dispersion[i],"fitted dispersion at row " + (i+1));
            if (omit) {
                baseline[i] = Double.NEGATIVE_INFINITY;
            } else {
                active++;
                baseline[i] = frozen == null ? 0 : frozen[i];
            }
        }
        double variance = prior == null ? estimate(y,sf,factors,means,dispersion,baseline,active) : prior;
        positive(variance,"prior variance");
        double penalty = 1 / variance / (LN2 * LN2);
        positive(penalty,"ridge penalty");
        int[] iterations = new int[m];
        double[][] values = new double[m][n];
        double[] norm = new double[n], mu = new double[n], work = new double[n];
        for (int i = 0; i < m; i++) {
            if (baseline[i] == Double.NEGATIVE_INFINITY) continue;
            double[] rowFactors = sf == null ? factors[i] : sf;
            double scale = Math.pow(2,baseline[i]);
            for (int j = 0; j < n; j++) {
                norm[j] = scale * rowFactors[j];
                positive(norm[j],"scaled normalization factor");
                // A fixed intercept gives a full-rank indicator design. Its initial
                // coefficients come from log(normalized count + 0.1).
                double start = frozen == null ? means[i] : y[i][j]/norm[j] + 0.1;
                mu[j] = Math.max(0.5,norm[j]*start);
            }
            iterations[i] = fit(y[i], norm, mu, work, dispersion[i], penalty, baseline, i, frozen != null, values[i]);
        }
        return new Result(values,baseline,variance,iterations,frozen == null && dominated > eligible * 0.1);
    }

    private static void positive(double x, String field) {
        if (!(x > 0) || !Double.isFinite(x))
            throw new IllegalArgumentException("Supply a finite positive " + field);
    }

    private static int fit(int[] y, double[] norm, double[] mu, double[] z, double alpha, double penalty,
                           double[] baseline, int row, boolean fixed, double[] beta) {
        double previous = 0;
        for (int step = 1; step <= LIMIT; step++) {
            // Eliminate the sample effects from the penalized normal equations.
            // beta[j] first holds w/(w+lambda), then the fitted log2 expression.
            double numerator = 0, denominator = INTERCEPT_PENALTY;
            for (int j = 0; j < y.length; j++) {
                double weight = mu[j] / (1 + alpha * mu[j]);
                z[j] = Math.log(mu[j] / norm[j]) + (y[j] - mu[j]) / mu[j];
                beta[j] = weight / (weight + penalty);
                double effective = penalty * beta[j];
                numerator += effective * z[j];
                denominator += effective;
            }
            double a = fixed ? 0 : numerator / denominator;
            if (!fixed) baseline[row] = a / LN2;
            double deviance = 0;
            boolean large = Math.abs(a) > 30;
            for (int j = 0; j < y.length; j++) {
                double b = beta[j] * (z[j] - a);
                if (!Double.isFinite(b))
                    throw new IllegalArgumentException("Unstable fit at row " + (row+1) + ". Check offsets and dispersion");
                large |= Math.abs(b) > 30;
                beta[j] = baseline[row] + b / LN2;
                mu[j] = Math.max(0.5, norm[j] * Math.exp(a+b));
                if (!large) deviance -= 2 * NegBinomial.density_mu(y[j], 1/alpha, mu[j], true);
            }
            if (large) return LIMIT;
            if (!Double.isFinite(deviance))
                throw new IllegalArgumentException("Nonfinite likelihood at row " + (row+1));
            if (step > 1 && Math.abs(deviance-previous)/(Math.abs(deviance)+0.1) < 1e-4) return step;
            previous = deviance;
        }
        return LIMIT;
    }

    // DESeq2 normalizes the precision weights to the number of retained
    // entries, then interpolates the two adjacent weighted order statistics.
    private static double estimate(int[][] y, double[] sf, double[][] factors, double[] means,
                                   double[] alpha, double[] baseline, int active) {
        int n = y[0].length;
        if ((long)n * active > Integer.MAX_VALUE)
            throw new IllegalArgumentException("Too many values for the empirical prior. Supply the prior variance");
        double[] x = new double[n * active];
        int[] row = new int[x.length];
        double[] weights = new double[y.length];
        double total = 0, error = 0;
        int size = 0;
        for (int i = 0; i < y.length; i++) {
            if (baseline[i] == Double.NEGATIVE_INFINITY || means[i] == 0) continue;
            double[] norm = sf == null ? factors[i] : sf;
            double scale = Math.pow(2,baseline[i]);
            double center = Math.log(means[i] + 0.5) / LN2;
            weights[i] = 1 / (1 / means[i] + alpha[i]);
            double add = weights[i] - error, next = total + add;
            error = (next - total) - add;
            total = next;
            for (int j = 0; j < n; j++) {
                double value = Math.log(y[i][j] / (scale*norm[j]) + 0.5) / LN2;
                if (!Double.isFinite(value)) throw new IllegalArgumentException("Check fixed intercepts and factors");
                x[size] = Math.abs(value - center);
                row[size++] = i;
            }
        }
        if (size < 2 || !(total > 0) || !Double.isFinite(total))
            throw new IllegalArgumentException("Cannot estimate a prior. Supply a positive prior variance");
        for (int i = 0; i < weights.length; i++) weights[i] = weights[i] * (size/n) / total;
        double order = 1 + (size-1) * 0.95;
        int low = (int)order;
        double a = select(x,row,weights,size,low);
        double b = select(x,row,weights,size,Math.min(size,low+1));
        double sd = (a + (order-low)*(b-a)) / Z975;
        return sd * sd;
    }

    // Weighted selection with a three-way partition keeps equal observations
    // together without allocating boxed records for a large expression matrix.
    private static double select(double[] x, int[] row, double[] w, int size, double rank) {
        int left = 0, right = size;
        var random = new SplittableRandom(271828);
        while (right-left > 1) {
            double pivot = x[random.nextInt(left,right)];
            int lo = left, hi = right;
            for (int k = left; k < hi;) {
                if (x[k] == pivot) {
                    k++;
                    continue;
                }
                int from = k, to = x[k] < pivot ? lo++ : --hi;
                if (x[k] < pivot) k++;
                double v = x[from]; x[from] = x[to]; x[to] = v;
                int index = row[from]; row[from] = row[to]; row[to] = index;
            }
            double less = sum(row,w,left,lo);
            if (lo > left && rank <= less) {
                right = lo;
            } else {
                double through = less + sum(row,w,lo,hi);
                if (rank <= through || hi == right) return pivot;
                rank -= through;
                left = hi;
            }
        }
        return x[left];
    }

    private static double sum(int[] row, double[] w, int start, int end) {
        double value = 0, error = 0;
        for (int j = start; j < end; j++) {
            double add = w[row[j]] - error, next = value + add;
            error = (next - value) - add;
            value = next;
        }
        return value;
    }
}
