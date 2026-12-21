/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class ReduxPredictionTest {
    @Test void gaussianRatiosUseMaximumLikelihoodAndAnIntercept() throws IOException {
        // Balanced 2x2 experiment with two observations at every cell. RSS(full,A,B) = 8,16,40.
        double[] a = {-1,-1,-1,-1,1,1,1,1};
        double[] b = {-1,-1,1,1,-1,-1,1,1};
        double[] y = new double[8];
        for (int i = 0; i < 8; i++) y[i] = 6 + 2 * a[i] + b[i] + (i % 2 == 0 ? -1 : 1);
        var tests = ReduxPrediction.likelihood(y, a, b, false);
        // Upper one-df chi-square tails at 8*log(2) and 8*log(5).
        assertEquals(0.01853167775119957, tests.addSecond(), 1e-12);
        assertEquals(0.000332911182537865, tests.addFirst(), 1e-12);
        var swapped = ReduxPrediction.likelihood(y, b, a, false);
        assertEquals(tests.addFirst(), swapped.addSecond(), 1e-12);
        assertEquals(tests.addSecond(), swapped.addFirst(), 1e-12);
    }

    @Test void logisticRatiosMatchKnownGroupedBinomialLikelihoods() throws IOException {
        // The cell logits are additive. The full MLE reproduces .1, .3, .7 and .9.
        // Reduced A probabilities are .2 and .8, reduced B probabilities are .4 and .6.
        int[] cases = {1,3,7,9};
        double[] a = new double[40], b = new double[40], y = new double[40];
        for (int i = 0; i < y.length; i++) {
            int cell = i / 10;
            a[i] = cell / 2;
            b[i] = cell % 2;
            y[i] = i % 10 < cases[cell] ? 1 : 0;
        }
        var tests = ReduxPrediction.likelihood(y, a, b, true);
        // Chi-square statistics 2.594302865201364 and 16.403042342886856.
        assertEquals(0.10724862037385208, tests.addSecond(), 1e-10);
        assertEquals(0.000051202980544063, tests.addFirst(), 1e-12);
    }

    @Test void heldOutScoresUseOnlyTrainingRowsWithoutInterceptOrRescaling() throws IOException {
        double[] y = {1,3,-2,-4,9}, a = {1,1,0,0,0}, b = {0,0,1,1,0};
        // Disjoint indicators recover the two group means. An intercept would absorb the final 9.
        var fit = ReduxPrediction.combine(y, a, b, new double[]{0,1,4}, new double[]{0,1,-2});
        assertEquals(2, fit.first(), 1e-12);
        assertEquals(-3, fit.second(), 1e-12);
        assertArrayEquals(new double[]{0,-1,14}, fit.prediction(), 1e-12);
        fit.prediction()[2] = 99;
        assertEquals(14, fit.prediction()[2], 1e-12);
        var other = ReduxPrediction.combine(y, a, b, new double[]{-10}, new double[]{3});
        assertEquals(-29, other.prediction()[0], 1e-12);
    }

    @Test void rejectsSingularityAndPerfectFits() {
        double[] y = {1,2,0,4}, a = {1,1,0,0}, b = {0,1,1,0};
        assertThrows(IOException.class, () -> ReduxPrediction.likelihood(y, a, a, false));
        assertThrows(IOException.class, () -> ReduxPrediction.combine(y, b, b, a, b));
        double[] perfect = {2,5,3,0};
        assertThrows(IOException.class, () -> ReduxPrediction.likelihood(perfect, a, b, false));
        assertThrows(IOException.class, () -> ReduxPrediction.combine(perfect, a, b, a, b));
    }

    @Test void rejectsSeparatedAndUnencodedBinaryOutcomes() {
        double[] a = {-1,-1,0,0,1,1}, b = {0,1,0,1,0,1};
        assertThrows(IOException.class, () -> ReduxPrediction.likelihood(new double[]{0,0,0,1,1,1}, a, b, true));
        assertThrows(IOException.class, () -> ReduxPrediction.likelihood(new double[]{0,0,1,0,1,2}, a, b, true));
        assertThrows(IOException.class, () -> ReduxPrediction.likelihood(new double[6], a, b, true));
    }

    @Test void refusesUnalignedOrNonfiniteData() {
        double[] y = {1,3,-2,-4,9}, a = {1,1,0,0,0}, b = {0,0,1,1,0};
        assertThrows(IOException.class, () -> ReduxPrediction.likelihood(y, a, new double[4], false));
        assertThrows(IOException.class, () -> ReduxPrediction.combine(y, a, b, a, new double[3]));
        assertThrows(IOException.class, () -> ReduxPrediction.combine(y, a, b,
                new double[]{Double.NaN}, new double[]{1}));
        b[2] = Double.POSITIVE_INFINITY;
        assertThrows(IOException.class, () -> ReduxPrediction.likelihood(y, a, b, false));
    }
}
