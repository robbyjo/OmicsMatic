/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.regression;

import static org.junit.jupiter.api.Assertions.*;
import java.util.Arrays;
import org.jlinalg.compute.BackendPolicy;
import org.junit.jupiter.api.Test;

/** Synthetic controls for the R050 quantile grid. No participant data or study results. */
final class QuantileScoreGridTest {
    @Test void exactSlopesAndOlsRatiosMatchExhaustiveLinesAtAllNineteenQuantiles() {
        int n = 53;
        double[] score = new double[n], phenotype = new double[n];
        for (int i = 0; i < n; i++) {
            double covariate = i - 26;
            score[i] = Math.sin(1.73 * i) + .6 * Math.cos(.37 * i) + .03 * covariate;
            phenotype[i] = .65 * score[i] - .04 * covariate
                    + (.9 + .35 * Math.cos(.57 * i)) * Math.sin(2.31 * i + 1.8)
                    + .25 * Math.cos(.93 * i);
        }
        standardizeResiduals(score);
        standardizeResiduals(phenotype);
        double[][] x = new double[n][2], y = new double[n][1];
        double xx = 0, xy = 0;
        for (int i = 0; i < n; i++) {
            x[i][0] = 1;
            x[i][1] = score[i];
            y[i][0] = phenotype[i];
            xx += score[i] * score[i];
            xy += score[i] * phenotype[i];
        }
        double referenceOls = xy / xx;
        assertTrue(Math.abs(referenceOls) > .1);
        double ols = MultivariateRegression.fit(y, x, BackendPolicy.CPU).coefficients()[1];
        assertEquals(referenceOls, ols, 1e-12);
        for (int k = 1; k <= 19; k++) {
            double tau = k / 20.0;
            String label = "tau=" + tau;
            Line reference = bestLine(x, phenotype, tau);
            double[] dual = uniqueDual(x, phenotype, tau, reference);
            var fit = QuantileRegression.fitExact(phenotype, x, tau);
            checkOptimality(x, phenotype, tau, fit, reference.loss(), dual);
            assertEquals(reference.intercept(), fit.beta()[0], 2e-6, label);
            assertEquals(reference.slope(), fit.beta()[1], 2e-6, label);
            assertEquals(reference.slope() / referenceOls, fit.beta()[1] / ols, 4e-6, label);
        }
    }

    @Test void medianWithNonuniqueSlopesRequiresAnOptimalFace() {
        double[][] x = {{1, -1}, {1, -1}, {1, 1}, {1, 1}};
        double[] y = {-2, 0, 0, 2};
        // Each group's fitted median can lie anywhere between its two observations.
        assertEquals(2, loss(x, y, .5, 0, 0));
        assertEquals(2, loss(x, y, .5, 0, 2));
        var fit = QuantileRegression.fitExact(y, x, .5);
        checkOptimality(x, y, .5, fit, 2, new double[]{-.5, .5, -.5, .5});
        double left = fit.beta()[0] - fit.beta()[1], right = fit.beta()[0] + fit.beta()[1];
        assertTrue(left >= -2 - 1e-8 && left <= 1e-8);
        assertTrue(right >= -1e-8 && right <= 2 + 1e-8);
    }

    // Regress each variable separately on an intercept and the centered row index.
    private static void standardizeResiduals(double[] v) {
        double center = (v.length - 1) / 2.0, mean = Arrays.stream(v).average().orElseThrow();
        double xx = 0, xy = 0;
        for (int i = 0; i < v.length; i++) {
            xx += (i - center) * (i - center);
            xy += (i - center) * (v[i] - mean);
        }
        double ss = 0;
        for (int i = 0; i < v.length; i++) {
            v[i] -= mean + (i - center) * xy / xx;
            ss += v[i] * v[i];
        }
        double sd = Math.sqrt(ss / (v.length - 1));
        for (int i = 0; i < v.length; i++) v[i] /= sd;
    }

    private record Line(int first, int second, double intercept, double slope, double loss) { }

    // In two dimensions the check loss is piecewise linear with vertices at pair lines.
    private static Line bestLine(double[][] x, double[] y, double tau) {
        Line best = null;
        for (int i = 0; i < y.length; i++) {
            for (int j = 0; j < i; j++) {
                double dx = x[i][1] - x[j][1];
                if (dx == 0) continue;
                double slope = (y[i] - y[j]) / dx, intercept = y[i] - x[i][1] * slope;
                double loss = loss(x, y, tau, intercept, slope);
                if (best == null || loss < best.loss()) best = new Line(i, j, intercept, slope, loss);
            }
        }
        assertNotNull(best);
        return best;
    }

    private static double loss(double[][] x, double[] y, double tau, double intercept, double slope) {
        double total = 0;
        for (int i = 0; i < y.length; i++) {
            double residual = y[i] - intercept - slope * x[i][1];
            total += Math.max(tau * residual, (tau - 1) * residual);
        }
        return total;
    }

    // Solve X'z=0 for the two active rows. Strictly interior weights force both
    // residuals to zero at every optimum, uniquely determining the line.
    private static double[] uniqueDual(double[][] x, double[] y, double tau, Line line) {
        int a = line.first(), b = line.second();
        double[] z = new double[y.length];
        double sum = 0, weighted = 0;
        for (int i = 0; i < y.length; i++) {
            if (i == a || i == b) continue;
            double residual = y[i] - line.intercept() - line.slope() * x[i][1];
            z[i] = residual > 0 ? tau : tau - 1;
            sum += z[i];
            weighted += x[i][1] * z[i];
        }
        z[b] = (x[a][1] * sum - weighted) / (x[b][1] - x[a][1]);
        z[a] = -sum - z[b];
        for (int i : new int[]{a, b})
            assertTrue(z[i] > tau - 1 + 1e-6 && z[i] < tau - 1e-6, "nonunique at tau=" + tau);
        return z;
    }

    private static void checkOptimality(double[][] x, double[] y, double tau,
            QuantileRegressionResult fit, double optimum, double[] z) {
        String label = "tau=" + tau;
        assertTrue(fit.converged(), label);
        assertEquals(tau, fit.quantile(), label);
        double[] beta = fit.beta(), residuals = fit.residuals();
        double sum = 0, weighted = 0, dual = 0;
        double tolerance = 1e-7 * Math.max(1, optimum);
        for (int i = 0; i < y.length; i++) {
            assertTrue(z[i] >= tau - 1 && z[i] <= tau, label);
            sum += z[i];
            weighted += x[i][1] * z[i];
            dual += y[i] * z[i];
            double residual = y[i] - beta[0] - x[i][1] * beta[1];
            assertEquals(residual, residuals[i], 1e-12, label);
            double slack = residual >= 0 ? tau - z[i] : z[i] - (tau - 1);
            assertEquals(0, Math.abs(residual) * slack, tolerance, label);
        }
        assertEquals(0, sum, 1e-12, label);
        assertEquals(0, weighted, 1e-12, label);
        assertEquals(optimum, dual, 1e-11, label);
        assertEquals(dual, loss(x, y, tau, beta[0], beta[1]), tolerance, label);
        assertEquals(dual, fit.objective(), tolerance, label);
    }
}
