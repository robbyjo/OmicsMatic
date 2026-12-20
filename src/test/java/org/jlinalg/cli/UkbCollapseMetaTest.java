/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.UkbCollapseMeta.binary;
import static org.jlinalg.cli.UkbCollapseMeta.quantitative;
import static org.junit.jupiter.api.Assertions.*;

import java.util.Collections;
import java.util.List;
import org.jlinalg.cli.UkbCollapseMeta.Binary;
import org.jlinalg.cli.UkbCollapseMeta.Quantitative;
import org.junit.jupiter.api.Test;

class UkbCollapseMetaTest {
    private static void unavailable(double... values) {
        for (double value : values) assertTrue(Double.isNaN(value), "Expected unavailable value, got " + value);
    }

    @Test void publishedPkd1PreservesOrdinaryProbabilityConvolutionAndRefinedEstimate() {
        // Wang Supplementary Table 16 row 12, EUR and SAS. Rounding before
        // or after convolution changes the initial reciprocal-odds bracket.
        var fit = UkbExactCmh.test(List.of(new Binary(47, 126, 493, 268289), new Binary(1, 4, 18, 5536)));
        assertFalse(fit.refinedOnly());
        assertEquals(195.422305672197, fit.publishedScale().odds(), 1e-7);
        assertEquals(136.516349151447, fit.publishedScale().lower(), 1e-7);
        assertEquals(282.022299697375, fit.publishedScale().upper(), 1e-7);
        assertEquals(197.136781069665, fit.refined().odds(), 1e-7);
    }

    @Test void extremeMarginsPreserveLogProbabilityAndAvoidTiltingZeroMasses() {
        var b = new Binary(290, 10, 5, 100000);
        var fit = UkbExactCmh.test(List.of(b, b));
        assertTrue(fit.refinedOnly());
        assertEquals(0, fit.p());
        assertTrue(Double.isFinite(fit.log10P()) && fit.log10P() < -324);
        assertEquals(fit.refined(), fit.publishedScale());
        assertTrue(fit.refined().lower() < fit.refined().odds());
        assertTrue(fit.refined().odds() < fit.refined().upper());
    }

    @Test void publishedEngSingleStratumHasCrossProductOddsAndWoolfInterval() {
        // ENG ptv5pcnt row 123 reports 4/127 cases and 23/437685 controls.
        var fit = binary(List.of(new Binary(4, 123, 23, 437662)));
        assertEquals("FISHER", fit.method());
        assertEquals(618.8222, fit.estimate(), 0.00005);
        assertEquals(210.9042, fit.lower(), 0.00005);
        assertEquals(1815.7105, fit.upper(), 0.00005);
        assertEquals(0.5491908839726037, fit.se(), 1e-14);
        assertEquals(1.1786728712884886e-10, fit.p(), 1e-18);
        unavailable(fit.statistic(), fit.adjustedStatistic(), fit.adjustedP(), fit.q(), fit.qP(), fit.iSquared());
    }

    @Test void fisherBoundaryKeepsExactProbabilityWithoutPseudocounts() {
        var zero = binary(List.of(new Binary(0, 4, 3, 2)));
        var infinite = binary(List.of(new Binary(3, 2, 0, 4)));
        // Both tails have mass (15 + 6) / 126 under the fixed margins.
        assertEquals(1.0 / 6, zero.p(), 1e-14);
        assertEquals(zero.p(), infinite.p(), 1e-14);
        assertEquals(0.0, zero.estimate());
        assertEquals(Double.POSITIVE_INFINITY, infinite.estimate());
        unavailable(zero.lower(), zero.upper(), zero.se(), infinite.lower(), infinite.upper(), infinite.se());
        var noCarriers = binary(List.of(new Binary(0, 5, 0, 9)));
        assertEquals(1.0, noCarriers.p());
        unavailable(noCarriers.estimate(), noCarriers.lower(), noCarriers.upper(), noCarriers.se());
    }

    @Test void cmhMatchesBothApproximateR461TestsAndTheCommonOddsInterval() {
        // stats::mantelhaen.test on these tables with correct=FALSE and correct=TRUE.
        var first = new Binary(12, 5, 7, 10);
        var second = new Binary(8, 9, 4, 13);
        var fit = binary(List.of(first, second));
        assertEquals("CMH", fit.method());
        assertEquals(3.154929577464789, fit.estimate(), 1e-14);
        assertEquals(0.5214408549754241, fit.se(), 1e-14);
        assertEquals(1.1353725999944972, fit.lower(), 1e-12);
        assertEquals(8.766796590661423, fit.upper(), 1e-12);
        assertEquals(4.868852459016393, fit.statistic(), 1e-13);
        assertEquals(0.02734567890416915, fit.p(), 1e-13);
        assertEquals(3.8469945355191255, fit.adjustedStatistic(), 1e-13);
        assertEquals(0.04983521552109788, fit.adjustedP(), 1e-13);
        unavailable(fit.q(), fit.qP(), fit.iSquared());
        var swapped = binary(List.of(new Binary(7, 10, 12, 5), new Binary(4, 13, 8, 9)));
        assertEquals(1 / fit.estimate(), swapped.estimate(), 1e-14);
        assertEquals(1 / fit.upper(), swapped.lower(), 1e-13);
        assertEquals(1 / fit.lower(), swapped.upper(), 1e-13);
        assertEquals(fit.p(), swapped.p(), 1e-13);
    }

    @Test void cmhCorrectionLeavesSmallAbsoluteDeviationUnchanged() {
        var fit = binary(List.of(new Binary(1, 0, 0, 2), new Binary(0, 3, 1, 0)));
        assertEquals(8.0 / 9, fit.estimate(), 1e-14);
        assertEquals(0.01694915254237285, fit.statistic(), 1e-14);
        assertEquals(0.8964169676673136, fit.p(), 1e-13);
        assertEquals(fit.statistic(), fit.adjustedStatistic());
        assertEquals(fit.p(), fit.adjustedP());
    }

    @Test void cmhSeparatesAnUnboundedEstimateFromZeroInformation() {
        var empty = new Binary(0, 1, 0, 1);
        var fit = binary(List.of(new Binary(1, 0, 0, 1), empty));
        assertEquals(Double.POSITIVE_INFINITY, fit.estimate());
        assertEquals(1.0, fit.statistic());
        assertEquals(0.317310507862914, fit.p(), 1e-13);
        assertEquals(0.0, fit.adjustedStatistic());
        assertEquals(1.0, fit.adjustedP());
        unavailable(fit.se(), fit.lower(), fit.upper());
        var none = binary(List.of(empty, empty));
        unavailable(none.estimate(), none.lower(), none.upper(), none.se(), none.statistic(),
                none.p(), none.adjustedStatistic(), none.adjustedP());
    }

    @Test void singleQuantitativeEstimateHasNormalInferenceAndNoHeterogeneity() {
        var fit = quantitative(List.of(new Quantitative(-0.5, 0.25)));
        assertEquals("WALD", fit.method());
        assertEquals(-0.5, fit.estimate());
        assertEquals(0.25, fit.se());
        assertEquals(-2.0, fit.statistic());
        assertEquals(0.0455002638963584, fit.p(), 1e-13);
        assertEquals(-0.9899909961350135, fit.lower(), 1e-13);
        assertEquals(-0.0100090038649865, fit.upper(), 1e-13);
        unavailable(fit.adjustedStatistic(), fit.adjustedP(), fit.q(), fit.qP(), fit.iSquared());
    }

    @Test void inverseVarianceUsesNormalLimitsAndThreeHeterogeneityDegreesOfFreedom() {
        // Base R inverse variance, pnorm, qnorm and pchisq on the MetaAnalysisTest inputs.
        var fit = quantitative(List.of(new Quantitative(0.2, 0.1), new Quantitative(0.5, 0.2),
                new Quantitative(0.1, 0.15), new Quantitative(0.7, 0.25)));
        assertEquals("IVW", fit.method());
        assertEquals(0.25961653684841224, fit.estimate(), 1e-13);
        assertEquals(0.07343330694720969, fit.se(), 1e-13);
        assertEquals(3.535405766691774, fit.statistic(), 1e-13);
        assertEquals(0.00040714943241203287, fit.p(), 1e-15);
        assertEquals(0.11568989996620632, fit.lower(), 1e-13);
        assertEquals(0.40354317373061815, fit.upper(), 1e-13);
        assertEquals(6.035350509286997, fit.q(), 1e-13);
        assertEquals(0.10990295531017163, fit.qP(), 1e-13);
        assertEquals(0.5029286210662165, fit.iSquared(), 1e-13);
        unavailable(fit.adjustedStatistic(), fit.adjustedP());
    }

    @Test void homogeneousFiveStrataHaveZeroHeterogeneity() {
        var fit = quantitative(Collections.nCopies(5, new Quantitative(0.5, 0.5)));
        assertEquals(0.5, fit.estimate());
        assertEquals(0.5 / Math.sqrt(5), fit.se(), 1e-15);
        assertEquals(0.0, fit.q());
        assertEquals(1.0, fit.qP());
        assertEquals(0.0, fit.iSquared());
    }

    @Test void invalidCountsAndOversizedConditionalSupportsFailBeforeEnumeration() {
        for (var invalid : List.of(new Binary(-1, 8, 2, 4), new Binary(0, 0, 1, 0),
                new Binary(2, 3, Long.MAX_VALUE, 1), new Binary(Integer.MAX_VALUE, 1, 2, 3),
                new Binary(500000, 500000, 500000, 500000))) {
            assertThrows(IllegalArgumentException.class, () -> binary(List.of(invalid)));
        }
        assertThrows(IllegalArgumentException.class, () -> binary(List.of()));
        assertThrows(IllegalArgumentException.class, () -> binary(Collections.nCopies(6, new Binary(2, 3, 4, 5))));
    }

    @Test void invalidEstimatesAndUnrepresentableWeightsAreRejected() {
        for (var invalid : List.of(new Quantitative(Double.NaN, 0.5), new Quantitative(1, Double.POSITIVE_INFINITY),
                new Quantitative(0, 0), new Quantitative(0, -1), new Quantitative(1, 1e-155),
                new Quantitative(1, 1e200))) {
            assertThrows(IllegalArgumentException.class, () -> quantitative(List.of(invalid)));
        }
        assertThrows(IllegalArgumentException.class, () -> quantitative(List.of()));
        assertThrows(IllegalArgumentException.class, () -> quantitative(Collections.nCopies(6, new Quantitative(2, 1))));
        assertThrows(IllegalArgumentException.class, () -> quantitative(Collections.nCopies(2, new Quantitative(1, 1e-154))));
        assertThrows(IllegalArgumentException.class, () -> quantitative(List.of(
                new Quantitative(1e200, 1), new Quantitative(-1e200, 1))));
    }
}
