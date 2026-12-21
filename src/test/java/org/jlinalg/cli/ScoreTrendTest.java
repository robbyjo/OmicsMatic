/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import org.junit.jupiter.api.Test;

class ScoreTrendTest {
    private static final double[] TAU = {0.125, 0.25, 0.5, 0.75, 0.875};
    private static final double[] SLOPES = {0.185, 0.135, 0.190, 0.160, 0.320};

    private static double[][] covariance() {
        double[] sd = {0.020, 0.030, 0.015, 0.040, 0.025};
        double[][] v = new double[sd.length][sd.length];
        for (int i = 0; i < sd.length; i++)
            for (int j = 0; j < sd.length; j++) v[i][j] = Math.scalb(sd[i] * sd[j], -Math.abs(i - j));
        return v;
    }

    @Test void fullCovarianceFitsMatchIndependentAr1Contrasts() throws IOException {
        // Calculated with rational arithmetic after dividing by the marginal SDs.
        // The AR(1) sum of squares is e[0]^2 + sum((e[i] - e[i-1]/2)^2)/(3/4).
        // det(V) = product(sd^2) * (3/4)^4.
        var result = ScoreTrend.fit(TAU, SLOPES, covariance());
        var a = result.linear();
        assertArrayEquals(new double[] {0.14911489197560043, 0.16392208175289585}, a.beta(), 1e-13);
        assertArrayEquals(new double[] {0.02217803360665772, 0.040658123848670034}, a.se(), 1e-13);
        assertEquals(1.7736198956933143e-11, a.p()[0], 1e-22);
        assertEquals(5.537064891030299e-05, a.p()[1], 1e-16);
        assertEquals(22.649674626315036, a.q(), 1e-12);
        assertEquals(3.1818754253328745, a.logLikelihood(), 1e-12);

        assertEquals(16.25474844216127, a.qm(), 1e-12);
        assertEquals(a.p()[1], a.qmP(), 1e-16);
        var b = result.quadratic();
        assertArrayEquals(new double[] {0.21796113969747438, -0.23216626457061268, 0.41877689189742767},
                b.beta(), 1e-13);
        assertArrayEquals(new double[] {0.030636125070065752, 0.12821440609564633, 0.12856235098632907},
                b.se(), 1e-13);
        assertEquals(1.1230789654046794e-12, b.p()[0], 1e-23);
        assertEquals(0.07017710885331016, b.p()[1], 1e-13);
        assertEquals(0.0011244437009904223, b.p()[2], 1e-15);
        assertEquals(12.039126799111944, b.q(), 1e-12);
        assertEquals(8.48714933893442, b.logLikelihood(), 1e-12);
        assertEquals(26.86529626936436, b.qm(), 1e-12);
        assertEquals(1.4664762631983264e-06, b.qmP(), 1e-18);
        assertEquals(result.likelihoodRatio(), b.qm() - a.qm(), 1e-12);
        assertEquals(10.610547827203092, result.likelihoodRatio(), 1e-12);
        assertEquals(2 * (b.logLikelihood() - a.logLikelihood()), result.likelihoodRatio(), 1e-12);
        assertEquals(b.p()[2], result.p(), 1e-15);
    }

    @Test void simultaneousRowPermutationAndUnitChangesPreserveInference() throws IOException {
        var original = ScoreTrend.fit(TAU, SLOPES, covariance());
        var v = covariance();
        int[] order = {2, 1, 4, 0, 3};
        for (double scale : new double[] {1e-90, 1e90}) {
            double[] t = new double[5], y = new double[5];
            double[][] scaled = new double[5][5];
            for (int i = 0; i < 5; i++) {
                t[i] = TAU[order[i]];
                y[i] = scale * SLOPES[order[i]];
                for (int j = 0; j < 5; j++) scaled[i][j] = scale * scale * v[order[i]][order[j]];
            }
            var result = ScoreTrend.fit(t, y, scaled);
            for (int j = 0; j < 3; j++) {
                assertEquals(original.quadratic().beta()[j], result.quadratic().beta()[j] / scale, 1e-12);
                assertEquals(original.quadratic().se()[j], result.quadratic().se()[j] / scale, 1e-12);
            }
            assertEquals(original.linear().logLikelihood() - 5 * Math.log(scale),
                    result.linear().logLikelihood(), 1e-11);
            assertEquals(original.likelihoodRatio(), result.likelihoodRatio(), 1e-12);
            assertEquals(original.p(), result.p(), 1e-15);
        }
    }

    @Test void retainsTinyUpperTailsForStrongCurvature() throws IOException {
        double[] t = {0.125, 0.25, 0.375, 0.5, 0.625};
        // The quadratic contrast (2, -1, -2, -1, 2) is orthogonal to both 1 and t.
        double[] y = {72, -36, -72, -36, 72};
        double[][] v = new double[5][5];
        for (int i = 0; i < 5; i++) v[i][i] = 14;
        var result = ScoreTrend.fit(t, y, v);
        assertEquals(36 * 36, result.likelihoodRatio(), 1e-10);
        assertEquals(8.36524813159477e-284, result.p(), 1e-294);
        assertEquals(result.p(), result.quadratic().p()[2], 1e-294);
    }

    @Test void constantEffectHasNoTrendOrLackOfFit() throws IOException {
        var result = ScoreTrend.fit(TAU, new double[] {1, 1, 1, 1, 1}, covariance());
        assertArrayEquals(new double[] {1, 0, 0}, result.quadratic().beta(), 0);
        assertEquals(0, result.linear().q());
        assertEquals(0, result.quadratic().q());
        assertEquals(0, result.likelihoodRatio());
        assertEquals(1, result.p());
        assertEquals(0, result.quadratic().qm());
        assertEquals(1, result.quadratic().qmP());
    }

    @Test void rejectsIndefiniteSingularAndMalformedCovariances() {
        for (double rho : new double[] {1, -1, 1.01, Double.NaN, Double.POSITIVE_INFINITY}) {
            double[][] v = covariance();
            v[0][1] = v[1][0] = rho * Math.sqrt(v[0][0] * v[1][1]);
            assertThrows(IOException.class, () -> ScoreTrend.fit(TAU, SLOPES, v));
        }
        var v = covariance();
        v[2][3] = 0;
        assertThrows(IOException.class, () -> ScoreTrend.fit(TAU, SLOPES, v));
        v[3][2] = 0;
        v[1][1] = 0;
        assertThrows(IOException.class, () -> ScoreTrend.fit(TAU, SLOPES, v));
        v[1] = new double[3];
        assertThrows(IOException.class, () -> ScoreTrend.fit(TAU, SLOPES, v));
    }

    @Test void rejectsRankDeficiencyAndInvalidObservations() {
        double[] repeated = {0.125, 0.125, 0.875, 0.875, 0.875};
        assertThrows(IOException.class, () -> ScoreTrend.fit(repeated, SLOPES, covariance()));
        assertThrows(IOException.class, () -> ScoreTrend.fit(TAU, new double[4], covariance()));
        double[] t = TAU.clone();
        t[0] = 0;
        assertThrows(IOException.class, () -> ScoreTrend.fit(t, SLOPES, covariance()));
        double[] y = SLOPES.clone();
        y[4] = Double.NaN;
        assertThrows(IOException.class, () -> ScoreTrend.fit(TAU, y, covariance()));
    }
}
