/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

final class ReduxStatsTest {
    private static final double EPS = 1e-12;
    private static final double[] FIRST = {1, 1, 1, 1, -1, -1, -1, -1};
    private static final double[] SECOND = {1, 1, -1, -1, 1, 1, -1, -1};

    // Three centered orthogonal contrasts give correlations .3, -.3 and 0 exactly in theory.
    private static double[] outcome() {
        double[] y = new double[8];
        for (int i = 0; i < y.length; i++) {
            double residual = (i % 2 == 0 ? 1 : -1) * Math.sqrt(.82);
            y[i] = .3 * FIRST[i] - .3 * SECOND[i] + residual;
        }
        return y;
    }

    @Test void oppositeSignsDistinguishCorrelationFromSquaredCorrelation() throws IOException {
        var pair = ReduxStats.paired(outcome(), FIRST, SECOND, 8);
        var signed = pair.signed();
        assertEquals(.3, signed.first(), EPS);
        assertEquals(-.3, signed.second(), EPS);
        assertEquals(.6, signed.delta(), EPS);
        // The shared outcome contributes covariance .0369 / 8.
        assertEquals(.8281 / 8, signed.varFirst(), EPS);
        assertEquals(.8281 / 8, signed.varSecond(), EPS);
        assertEquals(1.5824 / 8, signed.variance(), EPS);
        assertEquals(.1773108696374336, signed.p(), EPS);
        assertEquals(.6 - 1.96 * Math.sqrt(1.5824 / 8), signed.lower(), EPS);
        assertEquals(.6 + 1.96 * Math.sqrt(1.5824 / 8), signed.upper(), EPS);
        assertTrue(Double.isNaN(signed.nested()));
        assertTrue(Double.isNaN(signed.lrt()));

        var squared = pair.squared();
        assertEquals(.09, squared.first(), EPS);
        assertEquals(.09, squared.second(), EPS);
        assertEquals(0, squared.delta(), EPS);
        assertEquals(.6228 / 8, squared.variance(), EPS);
        assertEquals(1, squared.p(), EPS);

        var reverse = ReduxStats.paired(outcome(), SECOND, FIRST, 8).signed();
        assertEquals(-signed.delta(), reverse.delta(), EPS);
        assertEquals(signed.p(), reverse.p(), EPS);
        assertEquals(-signed.upper(), reverse.lower(), EPS);
    }

    private static double[] correlatedScore() {
        double[] score = new double[8];
        for (int i = 0; i < score.length; i++) score[i] = 3 * FIRST[i] + 4 * SECOND[i];
        return score;
    }

    @Test void pairedSquaredTestsUseNvForVarianceAndObservedNForLrt() throws IOException {
        // r1 = .3, r2 = -.06, r12 = .6. One-df tails are erfc(sqrt(statistic / 2)).
        var diff = ReduxStats.paired(outcome(), FIRST, correlatedScore(), 10).squared();
        assertEquals(.0864, diff.delta(), EPS);
        assertEquals(.391433601024 / 10, diff.variance(), EPS);
        assertEquals(.6623278359901277, diff.p(), EPS);
        assertEquals(.308953103793141, diff.nested(), EPS);
        assertEquals(.39430222251962443, diff.lrt(), EPS);

        var reverse = ReduxStats.paired(outcome(), correlatedScore(), FIRST, 10).squared();
        assertEquals(-diff.delta(), reverse.delta(), EPS);
        assertEquals(diff.p(), reverse.p(), EPS);
        assertEquals(1, reverse.nested(), EPS);
        assertEquals(1, reverse.lrt(), EPS);
    }

    @Test void orthogonalModelUsesPredictorCountForVarianceAndLrt() throws IOException {
        var fit = ReduxStats.fit(outcome(), new double[][] {FIRST, SECOND}, 8);
        assertEquals(.18, fit.rsq(), EPS);
        double scale = .82 * .82 / 8;
        assertEquals(4 * scale * (scale + .18), fit.variance(), EPS);
        // The chi-square survival function with two df is exp(-statistic / 2).
        assertEquals(Math.pow(.82, 4), fit.lrt(), EPS);
        assertEquals(.1433539567208214, fit.p(), EPS);
        var single = ReduxStats.model(.18, 1, 8, 8);
        assertEquals(single.lower(), fit.lower(), EPS);
        assertEquals(single.upper(), fit.upper(), EPS);
    }

    @Test void nestedComparisonIsInvariantToAddingSomeRetainedScoreToTheNewPredictor() throws IOException {
        var nested = ReduxStats.nested(outcome(), FIRST, SECOND, 8);
        assertEquals(.18, nested.first(), EPS);
        assertEquals(.09, nested.second(), EPS);
        assertEquals(.09, nested.delta(), EPS);
        // At c = 0 the gradient is (0, -.6, .18) and cov(b,c) = .273 / 8.
        assertEquals(.271548 / 8, nested.variance(), EPS);
        assertEquals(.35110478863312256, nested.p(), EPS);
        assertEquals(nested.p(), nested.nested(), EPS);
        assertEquals(.3613712996026516, nested.lrt(), EPS);

        var adjusted = ReduxStats.nested(outcome(), FIRST, correlatedScore(), 8);
        assertEquals(nested.delta(), adjusted.delta(), EPS);
        assertEquals(nested.variance(), adjusted.variance(), EPS);
        assertEquals(nested.lower(), adjusted.lower(), EPS);
        assertEquals(nested.upper(), adjusted.upper(), EPS);
    }

    @Test void nullModelUsesVarianceSampleCountAndDoesNotClipTheInterval() throws IOException {
        var fit = ReduxStats.model(0, 2, 8, 10);
        assertEquals(.04, fit.variance(), EPS);
        assertEquals(1, fit.p(), EPS);
        assertEquals(1, fit.lrt(), EPS);
        // One-df central chi-square quantiles, shifted by one and divided by nv.
        assertEquals((.0009820691171752583 - 1) / 10, fit.lower(), EPS);
        assertEquals((5.023886187314888 - 1) / 10, fit.upper(), EPS);
    }

    @Test void publishedHeightIntervalsAtInferredSampleCount() throws IOException {
        var first = ReduxStats.model(.121579575077633, 1, 250629, 250629);
        assertEquals(.119190069286422, first.lower(), 2e-11);
        assertEquals(.123986577115622, first.upper(), 2e-11);
        var second = ReduxStats.model(.12179149440545, 1, 250629, 250629);
        assertEquals(.119400474248912, second.lower(), 2e-11);
        assertEquals(.12420000236731, second.upper(), 2e-11);
    }

    @Test void invalidModelsCannotReportInference() {
        for (double rsq : new double[] {-.1, 1, 1.1, Double.NaN, Double.POSITIVE_INFINITY}) {
            assertThrows(IOException.class, () -> ReduxStats.model(rsq, 1, 8, 8));
        }
        assertThrows(IOException.class, () -> ReduxStats.model(.1, 0, 8, 8));
        assertThrows(IOException.class, () -> ReduxStats.model(.1, 1, 8, 0));
        assertThrows(IOException.class, () -> ReduxStats.model(.1, 2, 3, 3));
        assertThrows(IOException.class, () -> ReduxStats.fit(FIRST, new double[][] {FIRST}, 8));
        assertThrows(IOException.class, () -> ReduxStats.correlation(FIRST, new double[8]));
        assertThrows(IOException.class, () -> ReduxStats.correlation(FIRST, new double[7]));
        assertThrows(IOException.class, () -> ReduxStats.standardize(new double[] {1, Double.NaN}));
    }

    @Test void pairedScoresRejectCollinearityAndUndefinedSquaredEffectVariance() {
        double[] negative = {-1, -1, -1, -1, 1, 1, 1, 1};
        assertThrows(IOException.class, () -> ReduxStats.paired(outcome(), FIRST, FIRST, 8));
        assertThrows(IOException.class, () -> ReduxStats.paired(outcome(), FIRST, negative, 8));
        assertThrows(IOException.class, () -> ReduxStats.paired(new double[] {1, -1, 0, 0},
                new double[] {0, 0, 1, -1}, new double[] {1, 1, -1, -1}, 4));
    }
}
