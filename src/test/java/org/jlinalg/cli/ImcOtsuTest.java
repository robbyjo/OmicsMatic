/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;

class ImcOtsuTest {
    // Controls from the EBImage 4.52.0 score in R with range = range(x), levels = 65536.
    @Test void averagesOutermostMaximaEvenWhenTheyAreSeparated() {
        assertEquals(2, ImcOtsu.threshold(new double[]{0, 0, 4, 4}));
        // The two winning gaps are bins 2..32767 and 32770..65535 (one-based).
        assertEquals(32768, ImcOtsu.threshold(new double[]{0, 32768, 32769, 65536}));
    }

    @Test void currentBinIsIncludedInBothMeansEvenWithNoEmptyBins() {
        double[] ramp = IntStream.rangeClosed(0, 65536).asDoubleStream().toArray();
        assertEquals(32767.5, ImcOtsu.threshold(ramp));
    }

    @Test void rightClosedBinsUseTheRHistogramTolerance() {
        assertEquals(32767.5, ImcOtsu.threshold(new double[]{0, 16384, 49152, 65536}));
        assertEquals(32767.5, ImcOtsu.threshold(new double[]{0, 16384 + 1e-8, 49152, 65536}));
        assertEquals(32768, ImcOtsu.threshold(new double[]{0, 16384 + 1e-6, 49152, 65536}));
    }

    @Test void supportsFractionalIntensitiesAndNonzeroMinimumWithoutChangingPixels() {
        double[] pixels = {0.2, 0.234, 3.3, 1.11, 0.123, 2.52, 4.32};
        double[] copy = pixels.clone();
        assertEquals(1.8149988784790039, ImcOtsu.threshold(pixels), 1e-15);
        assertArrayEquals(copy, pixels);
        assertEquals(5.8000411987304688, ImcOtsu.threshold(new double[]{0, 1, 2, 2.5, 2.6, 9, 16, 17}));
    }

    @Test void preservesASplitAtExtremeFiniteScales() {
        assertEquals(Double.MAX_VALUE / 2, ImcOtsu.threshold(new double[]{0, Double.MAX_VALUE}));
        assertEquals(0, ImcOtsu.threshold(new double[]{0, Double.MIN_VALUE}));
        assertEquals(1, ImcOtsu.threshold(new double[]{1, Math.nextUp(1.0)}));
    }

    @Test void reportsUnsplitChannelsAndRejectsInvalidIntensities() {
        assertTrue(Double.isNaN(ImcOtsu.threshold(new double[]{7})));
        assertTrue(Double.isNaN(ImcOtsu.threshold(new double[]{0, 0})));
        assertThrows(IllegalArgumentException.class, () -> ImcOtsu.threshold(new double[0]));
        for (double x : new double[]{-1, Double.NaN, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class, () -> ImcOtsu.threshold(new double[]{0, x, 1}));
    }
}
