/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import jdistlib.Normal;
import org.apache.commons.math3.special.Gamma;

/**
 * Quantitative REMETA 0.9.0 score tests on one aligned mask. See src/stat/tests.cpp
 * and src/meta/htp_meta_analyzer.cpp at rgcgithub/remeta tag v0.9.0.
 * The caller checks PSD on the full covariance before extracting principal submatrices.
 * All returned logP values are positive -log10(P), including the individual rho tails.
 */
final class RemetaScoreTests {
    private RemetaScoreTests() {}

    private static final double LN10 = Math.log(10);
    private static final double[] GRID = {0, .01, .04, .09, .16, .25, .5, 1};
    record Burden(double score, double variance, double chisq, double logP) {}
    record Rho(double rho, double effectiveRho, double q, int rank, String method, double logP) {}
    record Skato(double logP, List<Rho> grid) {}

    private static int check(double[] score, double[] weights) {
        int n = score.length;
        if (n == 0 || weights.length != n) throw new ArithmeticException("Unaligned score and weight vectors");
        for (int i = 0; i < n; i++) {
            if (!Double.isFinite(score[i]) || !Double.isFinite(weights[i]) || weights[i] < 0)
                throw new ArithmeticException("Invalid score or weight at index " + i);
        }
        return n;
    }

    private static int check(double[] score, double[][] covariance, double[] weights) {
        int n = check(score, weights);
        if (covariance.length != n) throw new ArithmeticException("Unaligned score covariance");
        for (int i = 0; i < n; i++) {
            double[] row = covariance[i];
            if (row == null || row.length != n || !(row[i] >= 0) || !Double.isFinite(row[i]))
                throw new ArithmeticException("Invalid covariance row or variance at index " + i);
            for (int j = 0; j < i; j++) {
                double bound = Math.sqrt(row[i]) * Math.sqrt(covariance[j][j]);
                if (!Double.isFinite(row[j]) || row[j] != covariance[j][i] || Math.abs(row[j]) > bound*(1+1e-10))
                    throw new ArithmeticException("Invalid score covariance at " + i + "," + j);
            }
        }
        return n;
    }

    private static double checked(double value) {
        if (!(value >= 0 && Double.isFinite(value))) throw new ArithmeticException("Invalid REMETA statistic");
        return Math.max(0, value);
    }

    // Like chisq_df1 and chisq_dfk, use the leading incomplete-gamma term only
    // when the ordinary survival probability falls below representable range.
    private static double underflow(double x, double df) {
        double half = df / 2;
        return checked((x/2 + Gamma.logGamma(half) - (half-1)*Math.log(x/2)) / LN10);
    }

    private static double chi1(double x) {
        double log = Math.log(2) + Normal.cumulative(-Math.sqrt(x), 0, 1, true, true);
        return Math.exp(log) == 0 ? underflow(x, 1) : checked(Math.max(0, -log / LN10));
    }

    /** Signed weighted sum and the full variance w' C w, including cross terms. */
    static Burden wst(double[] score, double[][] covariance, double[] weights) {
        int n = check(score, covariance, weights);
        double[] terms = new double[n], rows = new double[n];
        double diagonal = 0;
        for (int i = 0; i < n; i++) {
            diagonal += weights[i]*covariance[i][i]*weights[i];
            terms[i] = score[i]*weights[i];
            rows[i] = weights[i]*RegenieQt.dot(covariance[i], weights);
        }
        double sum = Arrays.stream(terms).sum(), variance = Arrays.stream(rows).sum();
        // Perfect negative LD can cancel the burden up to rounding error.
        if (!(variance > 1e-12 * diagonal && Double.isFinite(variance)))
            throw new ArithmeticException("Unresolved weighted burden variance. Check for cancellation or perfect LD");
        double x = checked(sum*sum / variance);
        return new Burden(sum, variance, x, chi1(x));
    }

    /** Use final Cauchy weights and the marginal score variances, independent of LD availability. */
    static double acatv(double[] score, double[] variances, double[] weights) {
        int n = check(score, weights);
        if (variances.length != n) throw new ArithmeticException("Unaligned marginal variances");
        double[] logs = new double[n], w = new double[n];
        int count = 0;
        for (int i = 0; i < n; i++) {
            checked(variances[i]);
            if (weights[i] == 0 || variances[i] == 0) continue;
            double z = -Math.abs(score[i]) / Math.sqrt(variances[i]);
            double log = Math.log(2) + Normal.cumulative(z, 0, 1, true, true);
            // The HTP analyzer caps each marginal P at .99, even for one variant.
            logs[count] = checked(-Math.min(Math.log(.99), log) / LN10);
            w[count++] = weights[i];
        }
        if (count == 0) throw new ArithmeticException("No variants with positive weight and score variance");
        double total = Arrays.stream(w, 0, count).sum();
        for (int i = 0; i < count; i++)
            if (!(w[i]/total > 0)) throw new ArithmeticException("ACATV weights exceed numerical range");
        return checked(RegenieVcStats.acatV(Arrays.copyOf(logs, count), Arrays.copyOf(w, count)));
    }

    static double acatv(double[] score, double[][] covariance, double[] weights) {
        int n = check(score, covariance, weights);
        double[] variance = new double[n];
        for (int i = 0; i < n; i++) variance[i] = covariance[i][i];
        return acatv(score, variance, weights);
    }

    /** The upstream routine runs all eight rhos even at rank one. An unresolved rho
     * is omitted from both the returned diagnostics and the ACAT denominator. */
    static Skato skato(double[] score, double[][] covariance, double[] weights) {
        int n = check(score, covariance, weights);
        double[] u = new double[n], sums = new double[n];
        double[][] k = new double[n][n];
        for (int i = 0; i < n; i++) {
            u[i] = score[i] * weights[i];
            for (int j = 0; j <= i; j++) {
                double entry = weights[i] * covariance[i][j] * weights[j];
                if (!Double.isFinite(entry)) throw new ArithmeticException("Nonfinite weighted covariance");
                k[i][j] = k[j][i] = entry;
            }
        }
        for (int i = 0; i < n; i++) sums[i] = Arrays.stream(k[i]).sum();
        double total = Arrays.stream(sums).sum();
        if (!Double.isFinite(total)) throw new ArithmeticException("Nonfinite weighted covariance sum");
        double sum = Arrays.stream(u).sum();
        double qb = checked(sum*sum), qs = checked(RegenieQt.dot(u, u));
        var grid = new ArrayList<Rho>();
        for (double rho : GRID) {
            double effective = rho == 1 ? .999 : rho;
            RegenieVcStats.Rho r;
            try {
                r = RegenieVcStats.fixed(k, sums, total, qs, qb, effective);
            } catch (ArithmeticException failedRho) {
                continue;
            }
            double logP = r.value().logP();
            String method = r.value().method();
            if (r.rank() == 1 && Math.pow(10, -logP) == 0) {
                logP = underflow(r.value().chisq(), 1);
                method = "CHI1_ASYMPTOTIC";
            } else if (method.equals("LIU_LOG")) {
                double x = r.df() + (r.q() - r.mean()) * Math.sqrt(r.df() / r.sumSquares());
                logP = underflow(x, r.df());
                method = "LIU_ASYMPTOTIC";
            }
            grid.add(new Rho(rho, effective, r.q(), r.rank(), method, checked(logP)));
        }
        if (grid.isEmpty()) throw new ArithmeticException("No valid SKATO rho tests");
        try {
            return new Skato(checked(RemetaAcat.combine(grid.stream().map(Rho::logP).toList())), List.copyOf(grid));
        } catch (IOException error) {
            throw new ArithmeticException("SKATO ACAT failed. " + error.getMessage());
        }
    }
}
