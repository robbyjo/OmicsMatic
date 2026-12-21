/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import jdistlib.ChiSquare;
import org.jlinalg.compute.BackendPolicy;
import org.jlinalg.glm.Glm;
import org.jlinalg.glm.GlmFamilies;
import org.jlinalg.glm.GlmOptions;
import org.jlinalg.ols.Ols;
import org.jlinalg.ols.OlsOptions;
import org.jlinalg.ols.OlsResult;

/** R048 PRSComparator and PRSLinearComb_r2redux fits on aligned, complete data. */
final class ReduxPrediction {
    private ReduxPrediction() {}

    /** LRT_p_PRS1 adds B to the A-only model. LRT_p_PRS2 adds A to the B-only model. */
    record Tests(double addSecond, double addFirst) {}

    record Scores(double first, double second, double[] prediction) {
        Scores { prediction = prediction.clone(); }
        @Override public double[] prediction() { return prediction.clone(); }
    }

    static Tests likelihood(double[] y, double[] a, double[] b, boolean binary) throws IOException {
        validate(y, a, b, 4);
        if (binary) {
            for (double v : y) {
                if (v != 0 && v != 1) throw new IOException("Binary likelihood requires 0/1 outcomes");
            }
        }
        double full = logLikelihood(y, a, b, binary);
        double first = logLikelihood(y, a, null, binary);
        double second = logLikelihood(y, b, null, binary);
        return new Tests(pValue(full, first), pValue(full, second));
    }

    /** The caller scales the complete profiles and phenotype before splitting, as in R048. */
    static Scores combine(double[] yTrain, double[] aTrain, double[] bTrain,
                          double[] aTest, double[] bTest) throws IOException {
        validate(yTrain, aTrain, bTrain, 3);
        if (aTest == null || bTest == null || aTest.length == 0 || bTest.length != aTest.length)
            throw new IOException("Supply two nonempty, aligned test scores");
        // The study fits an unweighted, no-intercept Gaussian model even for a binary phenotype.
        double[][] design = new double[yTrain.length][2];
        for (int i = 0; i < yTrain.length; i++) {
            design[i][0] = aTrain[i];
            design[i][1] = bTrain[i];
        }
        double[] beta = linear(yTrain, design).coefficients();
        double[] prediction = new double[aTest.length];
        for (int i = 0; i < prediction.length; i++) {
            prediction[i] = beta[0] * aTest[i] + beta[1] * bTest[i];
            if (!Double.isFinite(prediction[i]))
                throw new IOException("Nonfinite held-out prediction at row " + (i + 1));
        }
        return new Scores(beta[0], beta[1], prediction);
    }

    private static void validate(double[] y, double[] a, double[] b, int minimum) throws IOException {
        if (y == null || a == null || b == null || y.length != a.length || y.length != b.length
                || y.length < minimum)
            throw new IOException("Require at least " + minimum + " aligned observations for the two-score fit");
        boolean varies = false;
        for (int i = 0; i < y.length; i++) {
            if (!Double.isFinite(y[i]) || !Double.isFinite(a[i]) || !Double.isFinite(b[i]))
                throw new IOException("Nonfinite outcome or score at row " + (i + 1));
            varies |= y[i] != y[0];
        }
        if (!varies) throw new IOException("A constant outcome cannot support the two-score analysis");
    }

    private static OlsResult linear(double[] y, double[][] design) throws IOException {
        OlsResult fit;
        try {
            fit = Ols.fit(y, design, OlsOptions.defaults(), BackendPolicy.CPU);
        } catch (IllegalArgumentException | ArithmeticException ex) {
            throw new IOException("Check linear score model rank and input values. " + ex.getMessage(), ex);
        }
        if (fit.rankDeficient() || !Double.isFinite(fit.logLikelihood()))
            throw new IOException("Rank-deficient or perfect linear score fit");
        // Match the scale-relative essentially-perfect-fit diagnostic used by summary.lm.
        double[] fitted = fit.fittedValues();
        double mean = 0, variance = 0;
        for (double v : fitted) mean += v / fitted.length;
        for (double v : fitted) variance += (v - mean) * (v - mean);
        double scale = mean * mean + variance / (fitted.length - 1);
        if (!(fit.residualVariance() > 1e-30 * scale))
            throw new IOException("Essentially perfect linear score fit. Check for outcome leakage");
        return fit;
    }

    private static double logLikelihood(double[] y, double[] a, double[] b, boolean binary)
            throws IOException {
        int p = b == null ? 2 : 3;
        double[][] design = new double[y.length][p];
        for (int i = 0; i < y.length; i++) {
            design[i][0] = 1;
            design[i][1] = a[i];
            if (b != null) design[i][2] = b[i];
        }
        if (!binary) return linear(y, design).logLikelihood();
        try {
            var fit = Glm.fit(y, design, GlmFamilies.binomial(), null, null,
                    GlmOptions.defaults(), BackendPolicy.CPU);
            if (!fit.converged() || fit.rank() != p || !Double.isFinite(fit.logLikelihood()))
                throw new IOException("Unestimable logistic score model. Check rank and separation. "
                        + fit.convergenceMessage());
            // An ordered partition certifies separation even if the IRLS tolerances were met.
            double maxControl = Double.NEGATIVE_INFINITY, minCase = Double.POSITIVE_INFINITY;
            double[] eta = fit.linearPredictor();
            for (int i = 0; i < y.length; i++) {
                if (!Double.isFinite(eta[i])) throw new IOException("Nonfinite logistic predictor");
                if (y[i] == 1) minCase = Math.min(minCase, eta[i]);
                else maxControl = Math.max(maxControl, eta[i]);
            }
            if (minCase > maxControl)
                throw new IOException("Separated logistic score model. Check outcome leakage");
            return fit.logLikelihood();
        } catch (IllegalArgumentException | ArithmeticException ex) {
            throw new IOException("Check logistic score model rank and separation. " + ex.getMessage(), ex);
        }
    }

    private static double pValue(double full, double reduced) throws IOException {
        double delta = full - reduced;
        if (delta < -1e-12 * (1 + Math.abs(reduced)) || !Double.isFinite(delta))
            throw new IOException("Invalid nested likelihoods. Check score model conditioning");
        // The full model adds exactly one coefficient. Gaussian likelihood uses ML variance RSS/n.
        return ChiSquare.cumulative(2 * Math.max(0, delta), 1, false, false);
    }
}
