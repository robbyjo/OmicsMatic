/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import org.jlinalg.compute.BackendPolicy;
import org.jlinalg.glm.Glm;
import org.jlinalg.glm.GlmFamilies;
import org.jlinalg.glm.GlmOptions;
import org.jlinalg.glm.GlmResult;

/** Unpenalized binary logistic regression for P088 with a unit first-column intercept. */
final class PrsDcmFit {
    private PrsDcmFit() {}

    record Result(double[] beta, double[] se, double[] fitted) {}

    static Result fit(double[][] x, double[] y) throws IOException {
        if (x == null || y == null || x.length != y.length || y.length == 0
                || x[0] == null || x[0].length == 0)
            throw new IOException("Provide a nonempty design and one outcome per row");
        int n = y.length, p = x[0].length;
        if (n <= p) throw new IOException("No residual degrees of freedom for the logistic model");
        int cases = 0;
        double[] scale = new double[p];
        for (int i = 0; i < n; i++) {
            if (x[i] == null || x[i].length != p || x[i][0] != 1)
                throw new IOException("Check predictor count and unit intercept at row " + (i+1));
            if (y[i] != 0 && y[i] != 1)
                throw new IOException("Expected outcome 0 or 1 at row " + (i+1));
            if (y[i] == 1) cases++;
            for (int j = 0; j < p; j++) {
                if (!Double.isFinite(x[i][j]))
                    throw new IOException("Nonfinite predictor at row " + (i+1) + ", column " + (j+1));
                scale[j] = Math.max(scale[j], Math.abs(x[i][j]));
            }
        }
        if (cases == 0 || cases == n) throw new IOException("The logistic model requires both cases and controls");
        for (int j = 1; j < p; j++)
            if (scale[j] == 0) throw new IOException("Rank deficiency at zero predictor column " + (j+1));

        // Scale before fitting. A PC's units should affect neither numerical rank nor convergence.
        double[] design = new double[n*p];
        for (int i = 0; i < n; i++)
            for (int j = 0; j < p; j++)
                design[i*p+j] = x[i][j] / scale[j];
        double[] initial = new double[p];
        initial[0] = Math.log(cases / (double) (n - cases));
        var options = GlmOptions.builder().initialCoefficients(initial)
                .relativeTolerance(1e-10).maximumIterations(60).build();
        GlmResult fit;
        try {
            // Full-rank pivoted QR, with a fresh weighted factorization at the accepted solution.
            fit = Glm.fit(y, design, n, p, GlmFamilies.binomial(), null, null, options, BackendPolicy.CPU);
        } catch (IllegalArgumentException | ArithmeticException | IllegalStateException ex) {
            throw new IOException("Logistic fit failed. Check rank and separation. " + ex.getMessage(), ex);
        }
        if (fit.rank() != p || !fit.converged() || fit.observations() != n)
            throw new IOException("No converged full-rank logistic fit. Check for separation. "
                    + fit.convergenceMessage());

        double[] eta = fit.linearPredictor(), fitted = fit.fittedMeans();
        double lowestCase = Double.POSITIVE_INFINITY, highestControl = Double.NEGATIVE_INFINITY;
        boolean varies = false;
        for (int i = 0; i < n; i++) {
            if (!Double.isFinite(eta[i]) || !(fitted[i] >= 0 && fitted[i] <= 1))
                throw new IOException("Nonfinite logistic predictor or invalid fitted probability");
            if (y[i] == 1) lowestCase = Math.min(lowestCase, eta[i]);
            else highestControl = Math.max(highestControl, eta[i]);
            varies |= eta[i] != eta[0];
        }
        // A separating threshold in the fitted linear predictor rules out a finite MLE.
        // Equality permits quasi-complete separation unless the entire predictor is constant.
        if (varies && lowestCase >= highestControl)
            throw new IOException("Complete or quasi-complete separation in the logistic fit");

        double[] beta = fit.coefficients(), se = fit.standardErrors();
        for (int j = 0; j < p; j++) {
            beta[j] /= scale[j];
            se[j] /= scale[j];
            if (!Double.isFinite(beta[j]) || !Double.isFinite(se[j]) || se[j] <= 0)
                throw new IOException("Unreportable logistic estimate or uncertainty in column " + (j+1));
        }
        return new Result(beta, se, fitted);
    }
}
