/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import org.junit.jupiter.api.Test;

class SmtModelTest {
    private static final double EPS = 2e-14;

    private static SmtModel.Result asymmetricOls() throws IOException {
        return SmtModel.fit(new double[] {1e6, 2e6}, new double[] {.25, 1}, new double[] {-.5},
                false, 90_000);
    }

    @Test void documentedThreeTraitExampleHasEqualAuxiliaryWeights() throws IOException {
        var model = SmtModel.fit(new double[] {1e5, 1e5, 1e5}, new double[] {.5, .5, .5},
                new double[] {.5, .5, .5}, false, 90_000);
        for (int i = 0; i < 3; i++) {
            assertEquals(10.5e-6, model.variances()[i], 1e-19);
            for (int j = 0; j < 3; j++)
                assertEquals((i == j ? 21. : 10.) / 451, model.weights()[i][j], EPS);
        }
    }

    @Test void olsKeepsNegativeWeightsAndFixedMarkerCount() throws IOException {
        var model = asymmetricOls();
        // In units of 1/4 million, V = [[5,-1],[-1,6]], C = [[1,-1],[-1,4]].
        assertArrayEquals(new double[] {1.25e-6, 1.5e-6}, model.variances(), 1e-20);
        assertArrayEquals(new double[] {5./29, -4./29}, model.weights()[0], EPS);
        assertArrayEquals(new double[] {-2./29, 19./29}, model.weights()[1], EPS);
        var differentMeff = SmtModel.fit(new double[] {1e6, 2e6}, new double[] {.25, 1},
                new double[] {-.5}, false, 12);
        assertArrayEquals(model.weights()[0], differentMeff.weights()[0]);
    }

    @Test void blupUsesPredictorSpecificAccuracyInCrossCovariance() throws IOException {
        // k = 2/3, 12/7 gives R² = 1/4, 1/8. Multiplying V and C by 32*120
        // gives [[8,1],[1,4]] and [[8,2],[4,4]], respectively.
        var model = SmtModel.fit(new double[] {180, 70}, new double[] {.5, .5},
                new double[] {.5}, true, 120);
        assertArrayEquals(new double[] {.25/120, .125/120}, model.variances(), 1e-17);
        assertArrayEquals(new double[] {30./31, 8./31}, model.weights()[0], EPS);
        assertArrayEquals(new double[] {12./31, 28./31}, model.weights()[1], EPS);
    }

    @Test void zeroCorrelationExcludesIndirectPredictorsForThatTargetOnly() throws IOException {
        var model = SmtModel.fit(new double[] {1e6, 1e6, 1e6}, new double[] {1, 1, 1},
                new double[] {.5, 0, -.25}, false, 90_000);
        assertArrayEquals(new double[] {7./15, 2./15, 0}, model.weights()[0], EPS);
        assertArrayEquals(new double[] {8./59, 27./59, -4./59}, model.weights()[1], EPS);
        assertArrayEquals(new double[] {0, -4./63, 31./63}, model.weights()[2], EPS);
    }

    @Test void scoringStandardizesWithinTraitUsingPopulationVarianceAndNoWeightNormalization()
            throws IOException {
        double[][] input = {{11, 11, 13, 13}, {-5, -1, -5, -1}};
        double[][] scores = asymmetricOls().apply(input);
        double a = Math.sqrt(1.25e-6) / 29;
        double b = Math.sqrt(1.5e-6) / 29;
        assertArrayEquals(new double[] {-5*a+4*b, -5*a-4*b, 5*a+4*b, 5*a-4*b}, scores[0], 1e-17);
        assertArrayEquals(new double[] {2*a-19*b, 2*a+19*b, -2*a-19*b, -2*a+19*b}, scores[1], 1e-17);
        assertArrayEquals(new double[] {11, 11, 13, 13}, input[0]);
        assertArrayEquals(new double[] {-5, -1, -5, -1}, input[1]);
    }

    @Test void validUnconstrainedEstimatesAreNotClipped() throws IOException {
        var model = SmtModel.fit(new double[] {1e6, 1e6}, new double[] {1, 1},
                new double[] {1.5}, false, 90_000);
        assertArrayEquals(new double[] {-1./7, 6./7}, model.weights()[0], EPS);
        var zero = SmtModel.fit(new double[] {1e6, 1e6}, new double[] {0, 1.5},
                new double[] {0}, false, 90_000);
        assertArrayEquals(new double[] {0, 0}, zero.weights()[0], EPS);
        assertEquals(.6, zero.weights()[1][1], EPS);
    }

    @Test void invalidTraitAndPairParametersFailBeforeScoring() {
        double[] n = {100, 200}, h = {.2, .5}, rg = {.3};
        assertThrows(IOException.class, () -> SmtModel.fit(n, new double[] {.2}, rg, true, 90_000));
        assertThrows(IOException.class, () -> SmtModel.fit(n, h, new double[0], false, 90_000));
        assertThrows(IOException.class, () -> SmtModel.fit(new double[] {0, 2}, h, rg, false, 90_000));
        assertThrows(IOException.class, () -> SmtModel.fit(n, new double[] {-.2, .2}, rg, false, 90_000));
        assertThrows(IOException.class, () -> SmtModel.fit(n, new double[] {0, .2}, rg, true, 90_000));
        assertThrows(IOException.class, () -> SmtModel.fit(n, h, new double[] {Double.NaN}, true, 90_000));
        assertThrows(IOException.class, () -> SmtModel.fit(n, h, rg, true, 0));
        assertThrows(IOException.class, () -> SmtModel.fit(n, new double[] {1.2, .2}, rg, true, 100));
    }

    @Test void singularCovarianceFailsWithoutRegularization() {
        var error = assertThrows(IOException.class, () -> SmtModel.fit(new double[] {200, 200},
                new double[] {1, 1}, new double[] {1}, true, 100));
        assertTrue(error.getMessage().contains("Singular"));
    }

    @Test void rejectUnalignedInsufficientConstantOrNonfiniteInputs() throws IOException {
        var model = asymmetricOls();
        assertThrows(IOException.class, () -> model.apply(new double[][] {{1, 2}}));
        assertThrows(IOException.class, () -> model.apply(new double[][] {{1}, {2}}));
        assertThrows(IOException.class, () -> model.apply(new double[][] {{1, 2}, {3, 4, 5}}));
        assertThrows(IOException.class, () -> model.apply(new double[][] {{1, 2, 3}, {.1, .1, .1}}));
        assertThrows(IOException.class, () -> model.apply(new double[][] {{1, 2}, {3, Double.NaN}}));
    }
}
