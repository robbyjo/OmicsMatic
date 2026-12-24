/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.apache.commons.math3.linear.*;
import jdistlib.Gamma;
import static org.jlinalg.cli.RegenieQt.dot;

/** Two sign-constrained regressions sharing an unrestricted variance estimate. */
final class RegenieSbat {
    private RegenieSbat() {}
    record Column(String id, String mask, RegenieMasks.Bin bin, double logP, double[] x, boolean sparse) {}
    record Direction(double[] beta, double statistic, double logP) {}
    record Fit(List<Column> retained, double[] ols, double sigma2, double[] weights,
               Direction pos, Direction neg, double logP, boolean sampled) {}

    // REGENIE residualizes dense genotypes in place. The sparse score correction
    // leaves the original, mean-imputed dosage in the joint regression matrix.
    static double[] sparseDosage(double[] g) {
        int zeros = 0;
        for (double value : g) if (value == 0) zeros++;
        return zeros >= (g.length + 1) / 2 ? g.clone() : null;
    }

    static double[] dense(double[] projected, int df) {
        double scale = Math.sqrt(dot(projected, projected) / df);
        if (!(scale >= 1e-6)) throw new ArithmeticException("Near-constant dense SBAT column");
        var x = projected.clone();
        for (int j = 0; j < x.length; j++) x[j] /= scale;
        return x;
    }

    // Pivoted Householder QR with incremental norm updates. Near ties can
    // change the cone selected for a rank-deficient set. Keep the marginal
    // burden rows intact and expose the retained joint design in sbat.tsv.
    static List<Column> independent(List<Column> input) throws IOException {
        var cols = new ArrayList<>(input);
        int p = cols.size();
        double[][] a = new double[p][];
        double[] current = new double[p], baseline = new double[p];
        for (int j = 0; j < p; j++) {
            a[j] = cols.get(j).x.clone();
            current[j] = baseline[j] = Math.sqrt(dot(a[j], a[j]));
        }
        double threshold = 0;
        for (int i = 0; i < p; i++) {
            int pivot = i;
            for (int j = i+1; j < p; j++) if (current[j] > current[pivot]) pivot = j;
            if (i == 0) threshold = 1e-7 * current[pivot];
            if (i >= a[i].length || current[pivot] <= threshold) return List.copyOf(cols.subList(0, i));
            if (i >= RegenieChiBar.MAX_RANK)
                throw new IOException("SBAT rank exceeds " + RegenieChiBar.MAX_RANK + ". Use the upstream genes method.");
            Collections.swap(cols, i, pivot);
            double[] q = a[pivot];
            a[pivot] = a[i];
            a[i] = q;
            current[pivot] = current[i];
            baseline[pivot] = baseline[i];
            double tail = 0;
            for (int k = i+1; k < q.length; k++) tail += q[k]*q[k];
            double tau = 0;
            if (tail > Double.MIN_NORMAL) {
                double beta = (q[i] < 0 ? 1 : -1)*Math.sqrt(q[i]*q[i]+tail);
                tau = (beta-q[i])/beta;
                for (int k = i+1; k < q.length; k++) q[k] /= q[i]-beta;
            }
            for (int j = i+1; j < p; j++) {
                if (current[j] == 0) continue;
                double[] v = a[j];
                double sum = 0;
                for (int k = i+1; k < q.length; k++) sum += q[k]*v[k];
                double step = tau*(v[i]+sum);
                v[i] -= step;
                for (int k = i+1; k < q.length; k++) v[k] -= q[k]*step;
                double r = Math.abs(v[i])/current[j];
                double remaining = (1-r)*(1+r), ratio = current[j]/baseline[j];
                if (remaining*ratio*ratio <= Math.sqrt(Math.ulp(1.))) {
                    double total = 0;
                    for (int k = i+1; k < q.length; k++) total += v[k]*v[k];
                    current[j] = baseline[j] = Math.sqrt(total);
                } else current[j] *= Math.sqrt(remaining);
            }
        }
        return input;
    }

    static Fit fit(List<Column> input, double[] y, int df, int draws, RegenieChiBar.Subsets rng) throws IOException {
        var retained = independent(input);
        int rank = retained.size();
        if (rank == 0 || rank >= df) throw new IOException("No SBAT residual degrees of freedom");
        RealMatrix x = new Array2DRowRealMatrix(y.length, rank);
        for (int j = 0; j < rank; j++) x.setColumn(j, retained.get(j).x);
        var trait = new ArrayRealVector(y, false);
        var ols = new QRDecomposition(x).getSolver().solve(trait);
        var residual = trait.subtract(x.operate(ols));
        double sigma2 = residual.dotProduct(residual) / (df-rank);
        if (!(sigma2 > 1e-25) || !Double.isFinite(sigma2)) throw new IOException("Unstable SBAT residual variance");
        var gram = x.transpose().multiply(x).getData();
        var weights = RegenieChiBar.weights(gram, draws, rng);
        var pos = direction(x, trait, sigma2, weights, 1);
        var neg = direction(x, trait, sigma2, weights, -1);
        long largest = 1;
        for (int i = 1; i <= rank/2; i++) largest = largest * (rank-i+1) / i;
        return new Fit(retained, ols.toArray(), sigma2, weights, pos, neg,
                RemetaAcat.combine(List.of(pos.logP, neg.logP)), largest > draws);
    }

    private static Direction direction(RealMatrix x, RealVector y, double sigma2, double[] weights,
                                       int sign) throws IOException {
        var beta = PracmaNnls.fit(x, sign > 0 ? y : y.mapMultiply(-1), 1e-10).coefficients();
        if (sign < 0) for (int j = 0; j < beta.length; j++) beta[j] = -beta[j];
        double[] fitted = x.operate(beta);
        double statistic = dot(fitted, fitted) / sigma2;
        // Upstream omits the atom at zero even for a boundary fit.
        double p = 0;
        for (int k = 1; k < weights.length; k++)
            p += weights[k]*Gamma.cumulative(statistic, k/2.0, 2, false, false);
        if (!(p >= 0 && p <= 1+1e-12 && Double.isFinite(statistic)))
            throw new IOException("Unstable SBAT mixture probability");
        return new Direction(beta, statistic, -Math.log10(Math.max(10*Double.MIN_NORMAL, Math.min(1, p))));
    }
}
