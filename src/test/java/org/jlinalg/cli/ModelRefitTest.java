/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class ModelRefitTest {
    private final double[] y = {4, 7, 6, 2, 9, 8, 12, 7};
    private final double[] score = {-1, 2, 3, 1, 4, 6, 5, 8};
    private final double[] a = {0, 1, 1, 0, 1, 0, 0, 1};
    private final double[] b = {1, 5, 3, 8, 6, 7, 4, 2};
    private final double[][] covariates = {a, b};

    @Test void refitsEveryDrawAgainstR() {
        // R 4.6.1, boot 1.3-32. set.seed(47); boot(d, f, R=12)
        // f refits lm(y~a+b) and lm(y~a+b+score) on d[i,], returning NA on rank loss.
        var result = ModelRefit.compute(y, score, covariates, 12, 47);
        assertArrayEquals(new double[]{0.37139210945376100, 0.21424013681720122}, result.observed(), 1e-12);
        double[][] expected = {
                {0.75975127190503022, 0.699689089881287751},
                {1, 1},
                {0.27872996007299344, 0.098412450091241777},
                {0.26453533617365366, 0.080669170217067099},
                {0.77942678194567405, 0.724283477432092537},
                {0.40536512667660229, 0.256706408345752868},
                {0.94864168369940316, 0.935802104624253950},
                {0.37352949689669590, 0.216911871120869848},
                {Double.NaN, Double.NaN},
                {0.41551339912732432, 0.269391748909155404},
                {0.34500210555043176, 0.181252631938039643},
                {0.53031880309962909, 0.412898503874536305}
        };
        assertEquals(1, result.invalid());
        assertEquals(expected.length, result.replicates().length);
        for (int i = 0; i < expected.length; i++)
            assertArrayEquals(expected[i], result.replicates()[i], 1e-12, "draw " + i);
    }

    @Test void interceptOnlyNullAgreesWithSquaredPearson() {
        var regression = ModelRefit.compute(y, score, new double[0][], 100, 1);
        var correlation = ModelBootstrap.compute(y, score, null, 100, 1);
        assertEquals(correlation.observed()[1], regression.observed()[0], 1e-12);
        assertEquals(correlation.invalid(), regression.invalid());
        for (int i = 0; i < 100; i++)
            assertEquals(correlation.replicates()[i][1], regression.replicates()[i][0], 1e-12);
    }

    @Test void adjustmentCanBeNegative() {
        double[] outcome = {1, -1, -1, 1};
        double[] predictor = {-2, -1, 1, 2};
        var result = ModelRefit.compute(outcome, predictor, new double[0][], 8, 17);
        assertArrayEquals(new double[]{0, -0.5}, result.observed(), 1e-12);
    }

    @Test void perfectFullFitIsValid() {
        double[] exact = new double[y.length];
        for (int i = 0; i < y.length; i++) exact[i] = 5 + 2 * a[i] - b[i] + 3 * score[i];
        var result = ModelRefit.compute(exact, score, covariates, 12, 47);
        assertArrayEquals(new double[]{1, 1}, result.observed(), 1e-12);
        assertEquals(1, result.invalid());
    }

    @Test void handlesExtremeUnitsAndLargeOffsetsWithoutMutatingInputs() {
        double[] shifted = Arrays.stream(y).map(v -> v + 0x1.0p50).toArray();
        double[] tiny = Arrays.stream(score).map(v -> Math.scalb(v, -1060)).toArray();
        double[] huge = Arrays.stream(b).map(v -> Math.scalb(v, 1020)).toArray();
        double[] untouched = huge.clone();
        var reference = ModelRefit.compute(y, score, covariates, 12, 47);
        var result = ModelRefit.compute(shifted, tiny, new double[][]{a, huge}, 12, 47);
        assertArrayEquals(untouched, huge);
        assertArrayEquals(reference.observed(), result.observed(), 1e-12);
        for (int i = 0; i < 12; i++)
            assertArrayEquals(reference.replicates()[i], result.replicates()[i], 1e-12);
    }

    @Test void rejectsUndefinedOutcomeAndVanishingNullResiduals() {
        assertThrows(IllegalArgumentException.class, () -> ModelRefit.compute(new double[8], score, covariates, 3, 1));
        double[] explained = new double[y.length];
        for (int i = 0; i < y.length; i++) explained[i] = 8 + 3 * a[i] - 2 * b[i];
        assertThrows(IllegalArgumentException.class, () -> ModelRefit.compute(explained, score, covariates, 3, 1));
    }

    @Test void rejectsRankLossInEitherDesign() {
        assertThrows(IllegalArgumentException.class, () -> ModelRefit.compute(y, score, new double[][]{a, a}, 3, 1));
        assertThrows(IllegalArgumentException.class, () -> ModelRefit.compute(y, b, covariates, 3, 1));
        assertThrows(IllegalArgumentException.class, () -> ModelRefit.compute(y, new double[8], covariates, 3, 1));
        double[] near = b.clone();
        near[0] += 1e-10;
        assertThrows(IllegalArgumentException.class, () -> ModelRefit.compute(y, near, covariates, 3, 1));
    }

    @Test void rejectsMalformedInputsAndInsufficientDegreesOfFreedom() {
        assertThrows(IllegalArgumentException.class, () -> ModelRefit.compute(y, score, covariates, 0, 1));
        assertThrows(IllegalArgumentException.class, () -> ModelRefit.compute(y, score, new double[][]{null}, 1, 1));
        assertThrows(IllegalArgumentException.class, () -> ModelRefit.compute(y, new double[7], covariates, 1, 1));
        assertThrows(IllegalArgumentException.class, () ->
                ModelRefit.compute(new double[]{1, 2, 3}, new double[]{3, 1, 2}, new double[][]{{1, 4, 5}}, 1, 1));
        double[] bad = a.clone();
        bad[0] = Double.POSITIVE_INFINITY;
        assertThrows(IllegalArgumentException.class, () -> ModelRefit.compute(y, score, new double[][]{bad}, 1, 1));
    }
}
