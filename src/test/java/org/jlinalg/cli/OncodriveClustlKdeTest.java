/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class OncodriveClustlKdeTest {
    // Independent numerical controls: NumPy 2.3.5 dense logaddexp over each 200 x 800
    // validation/training matrix, np.cov with equal weights, Python math.erfc for ndtr.
    @Test void contiguousFoldsRetainOrderBeforeGroupingDuplicates() {
        double[] blocks = new double[1000], interleaved = new double[1000];
        for (int i = 0; i < blocks.length; i++) {
            blocks[i] = i / 200;
            interleaved[i] = i % 5;
        }
        var a = new OncodriveClustlKde(blocks);
        var b = new OncodriveClustlKde(interleaved);
        assertEquals(1.0, a.bandwidth());
        assertEquals(0.1, b.bandwidth());
        assertEquals(0.20124570268999759, a.tail(3.75), 2e-15);
        assertEquals(0.19227522653845042, b.tail(3.75), 2e-15);
        assertEquals(1.5875648129437538e-9, a.tail(12), 1e-16);
        // The 200 equal maxima contribute together on the final positive bisection.
        assertEquals(2.2204460492503132e-17, b.tail(12), 1e-31);
    }

    @Test void denseInteriorGridWinnerBecomesAScaleFactorInFinalFit() {
        double[] scores = new double[1000];
        for (int i = 0; i < scores.length; i++) scores[i] = (i * 73 % 1000) / 25.0;
        var kde = new OncodriveClustlKde(scores);
        assertEquals(0.35938136638046275, kde.bandwidth(), 1e-16);
        assertEquals(0.9583409376801273, kde.tail(0), 3e-15);
        assertEquals(0.6994428208651973, kde.tail(12), 3e-15);
        assertEquals(0.020965121332425507, kde.tail(42), 3e-15);
        assertEquals(1.1102230246251566e-19, kde.tail(200), 1e-33);
    }

    @Test void repeatedScoresGiveTheSameResultAsUncompressedLikelihood() {
        double[] scores = new double[1000];
        for (int i = 0; i < scores.length; i++) scores[i] = (i * 191 % 1000 / 8) * 0.13;
        var kde = new OncodriveClustlKde(scores);
        assertEquals(0.21544346900318834, kde.bandwidth(), 1e-16);
        assertEquals(0.25753869627730364, kde.tail(12), 3e-15);
        assertEquals(0.012113979275487742, kde.tail(16.7), 3e-15);
        assertEquals(8.881784197001253e-19, kde.tail(200), 1e-32);
    }

    @Test void allZeroUsesOnePseudocountAndResolutionSearch() {
        double[] scores = new double[1000];
        var kde = new OncodriveClustlKde(scores);
        assertArrayEquals(new double[1000], scores);
        assertEquals(0.1, kde.bandwidth());
        assertEquals(0.5005, kde.tail(0), 2e-15);
        assertEquals(0.0005, kde.tail(1), 1e-18);
        assertEquals(7.827011290012509e-7, kde.tail(1.01), 2e-18);
        assertEquals(1.1102230246251566e-19, kde.tail(5), 1e-33);
    }

    @Test void singularRetryIsPrivateAndRejectsUnrepresentablePerturbation() {
        double[] scores = new double[1000];
        Arrays.fill(scores, 1);
        var kde = new OncodriveClustlKde(scores);
        assertEquals(1, scores[999]);
        assertEquals(0.5005, kde.tail(1), 2e-15);
        Arrays.fill(scores, 1000);
        var failure = assertThrows(IllegalArgumentException.class, () -> new OncodriveClustlKde(scores));
        assertTrue(failure.getMessage().contains("singular"));
    }

    @Test void validationFoldsWithNoNearbyTrainingPointsStayFinite() {
        double[] scores = new double[1000];
        for (int i = 0; i < scores.length; i++) scores[i] = 1000 * (i / 200);
        var kde = new OncodriveClustlKde(scores);
        assertEquals(1.0, kde.bandwidth());
        assertEquals(0.5, kde.tail(2000), 1e-15);
    }

    @Test void rejectsBadLengthsNonfiniteScoresAndUnresolvedSearch() {
        assertThrows(IllegalArgumentException.class, () -> new OncodriveClustlKde(null));
        assertThrows(IllegalArgumentException.class, () -> new OncodriveClustlKde(new double[999]));
        double[] scores = new double[1000];
        var kde = new OncodriveClustlKde(scores);
        scores[700] = Double.NaN;
        assertThrows(IllegalArgumentException.class, () -> new OncodriveClustlKde(scores));
        assertThrows(IllegalArgumentException.class, () -> kde.tail(Double.POSITIVE_INFINITY));
        assertThrows(IllegalArgumentException.class, () -> kde.tail(Double.MAX_VALUE));
    }
}
