/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;

/** Binary step 1 with a fixed logistic offset. Predictors are stored by column. */
final class RegenieLogisticRidge {
    private static final double EPS = 10 * Math.ulp(1.0);
    private final double[][] x;
    private final double[] y, offset, prob, weight;
    private final int begin, end; // Held-out half-open interval, empty for a full fit.

    RegenieLogisticRidge(double[][] x, double[] y, double[] offset, int begin, int end) {
        this.x = x;
        this.y = y;
        this.offset = offset;
        this.begin = begin;
        this.end = end;
        prob = new double[y.length];
        weight = new double[y.length];
    }

    private double linear(int i, double[] beta) {
        double eta = offset[i];
        for (int j = 0; j < x.length; j++) eta += x[j][i] * beta[j];
        return eta;
    }

    static double nll(double y, double probability) {
        return y == 1 ? -Math.log(probability) : -Math.log1p(-probability);
    }

    private double evaluate(double[] beta, double lambda) throws IOException {
        double deviance = lambda * RegenieQt.dot(beta, beta);
        for (int i = 0; i < y.length; i++) {
            if (i >= begin && i < end) continue;
            double eta = linear(i, beta);
            double p = eta > 30 ? 1 / (1 + EPS) : eta < -30 ? EPS / (1 + EPS)
                    : 1 - 1 / (1 + Math.exp(eta));
            prob[i] = p;
            weight[i] = p * (1 - p);
            if (!(weight[i] > 0) || !Double.isFinite(eta))
                throw new IOException("Invalid logistic weights. Check the covariate design and case counts");
            deviance += 2 * nll(y[i], p);
        }
        if (!Double.isFinite(deviance)) throw new IOException("Nonfinite logistic deviance");
        return deviance;
    }

    private double score(double[] beta, double lambda, double[] target) {
        double maximum = 0;
        for (int j = 0; j < x.length; j++) {
            double value = -lambda * beta[j];
            for (int i = 0; i < y.length; i++)
                if (i < begin || i >= end) value += x[j][i] * (y[i] - prob[i]);
            target[j] = value;
            maximum = Math.max(maximum, Math.abs(value));
        }
        return maximum;
    }

    // Held-out weights remain exactly zero, including during warm starts.
    private double[][] information(double lambda) throws IOException {
        double[][] gram = new double[x.length][];
        double[] weighted = new double[y.length];
        for (int j = 0; j < x.length; j++) {
            gram[j] = new double[j + 1];
            for (int i = 0; i < y.length; i++) weighted[i] = weight[i] * x[j][i];
            for (int k = 0; k <= j; k++) gram[j][k] = RegenieQt.dot(weighted, x[k]);
        }
        return RegenieRidge.factor(gram, lambda);
    }

    // The null model requires a decrease first, then retries without that requirement.
    // K-fold training uses the ordinary IRLS step. LOO uses penalized deviance backtracking.
    private boolean iterate(double[] beta, double lambda, boolean search) throws IOException {
        boolean baseline = lambda == 0;
        int limit = baseline ? 50 : 100;
        double before = evaluate(beta, lambda);
        double[] step = new double[x.length], trial = new double[x.length];
        score(beta, lambda, step);
        for (int iter = 1; iter <= limit; iter++) {
            RegenieRidge.substitute(information(lambda), step);
            double after;
            for (int attempt = 1; ; attempt++) {
                for (int j = 0; j < beta.length; j++) trial[j] = beta[j] + step[j];
                after = evaluate(trial, lambda);
                if (!search || after < before + (baseline ? 0 : 1e-6)) break;
                if (attempt == 25) {
                    if (baseline) {
                        evaluate(beta, lambda);
                        return false;
                    }
                    break;
                }
                for (int j = 0; j < step.length; j++) step[j] *= 0.5;
            }
            System.arraycopy(trial, 0, beta, 0, beta.length);
            if (score(beta, lambda, step) < (baseline ? 1e-6 : 1e-4)) return true;
            if (iter == limit) {
                double delta = Math.abs(after - before) / ((baseline ? 0.1 : 0.01) + Math.abs(after));
                return baseline ? delta > 0 && delta < 1e-6 : search && delta < 1e-8;
            }
            before = after;
        }
        return false;
    }

    double[] nullOffset() throws IOException {
        double[] beta = new double[x.length];
        if (!iterate(beta, 0, true) && !iterate(beta, 0, false))
            throw new IOException("Logistic null fit failed. Check for separation and redundant covariates");
        double[] fitted = new double[y.length];
        for (int i = 0; i < y.length; i++) fitted[i] = linear(i, beta);
        return fitted;
    }

    void fit(double[] beta, double lambda) throws IOException {
        if (!iterate(beta, lambda, begin == end))
            throw new IOException("Logistic ridge did not converge. Review case counts, design and folds");
    }

    // During selection accumulate loss only. The final pass emits genetic contributions
    // without the offset. Reuse the triangular factor and two scratch vectors for all rows.
    double predict(double[] beta, double lambda, double[][] contributions, int[] chromosome) throws IOException {
        boolean loo = begin == end;
        double[][] lower = loo ? information(lambda) : null;
        double[] v = new double[x.length];
        double[] held = loo ? new double[x.length] : beta;
        double loss = 0;
        int stop = loo ? y.length : end;
        for (int i = loo ? 0 : begin; i < stop; i++) {
            if (loo) {
                for (int j = 0; j < x.length; j++) v[j] = x[j][i];
                RegenieRidge.substitute(lower, v);
                double leverage = 0;
                for (int j = 0; j < x.length; j++) leverage += x[j][i] * v[j];
                double denom = 1 - weight[i] * leverage;
                if (!(denom > 0)) throw new IOException("Unstable logistic leverage. Review the fitted panel");
                double change = (y[i] - prob[i]) / denom;
                for (int j = 0; j < x.length; j++) held[j] = beta[j] - change * v[j];
            }
            if (contributions == null) {
                double p = 1 - 1 / (1 + Math.exp(linear(i, held)));
                loss += nll(y[i], Math.max(1e-5, Math.min(1 - 1e-5, p)));
            } else {
                for (int j = 0; j < x.length; j++)
                    contributions[chromosome[j] - 1][i] += x[j][i] * held[j];
            }
        }
        return loss;
    }
}
