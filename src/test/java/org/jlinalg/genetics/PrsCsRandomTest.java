/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;

/**
 * Reference values from NumPy 2.3.5 RandomState and the original PRS-CS fbc9ec0
 * gigrnd.py (SHA-256 a0abf794dd0026383e566dfdfea333559fa2bb1e6b55605453599e26fe2212cf).
 * Each test starts with numpy.random.seed and makes the calls in the order shown.
 */
class PrsCsRandomTest {
    private static void check(double expected, double actual) {
        assertEquals(expected, actual, 2e-13 * Math.max(1, Math.abs(expected)));
    }

    @Test void normalGammaAndGigShareOneStreamAndGaussianCache() {
        var r = new PrsCsRandom(0xffff_ffffL);
        check(0.6484086742306527, r.normal());
        check(0.004887685996866233, r.gamma(1, 0.27));
        check(3.800562862209423, r.gamma(0.34, 1.2));
        check(3.5532957909878378, r.gamma(18.25, 0.17));
        check(0.27846054485072913, r.gig(0.5, 2.7, 0.09));
        check(-0.026158136126360088, r.normal());
    }

    @Test void tinyEffectsZeroAndNegativeOrdersAndLargeArgumentsFollowOriginalGig() {
        var r = new PrsCsRandom(1427);
        check(0.1082782243777825, r.gig(0.5, 1.5, 2e-19));
        check(0.5137749486412387, r.gig(-0.45, 2, 1.4));
        check(0.11936331237019854, r.gig(0, 2, 0.01));
        check(6.768666026731243, r.gig(0, 1, 10));
        check(0.5233544553775005, r.gig(0.1, 1, 0.03));
        check(0.12788681114015962, r.gig(0.5, 100, 1.4));
        check(2.592907603754076, r.gig(2.25, 4, 1));
        check(0.3475488430970134, r.gig(-2.25, 4, 1));
        check(-0.009474974051989849, r.normal());
    }

    @Test void streamStaysAlignedAcrossRejectionsAndMtStateRefreshes() {
        double[] shapes = {0.5, 1, 1.5, 50};
        double[] orders = {0.1, 0.5, -0.15, 0};
        var r = new PrsCsRandom(0);
        double x = 0, y = 0;
        for (int i = 0; i < 256; i++) {
            x = r.gamma(shapes[i % 4], 0.251);
            y = r.gig(orders[i % 4], 2.3, 0.52);
            assertTrue(x > 0 && Double.isFinite(x) && y > 0 && Double.isFinite(y));
        }
        check(12.224719820264841, x);
        check(2.098779714496156, y);
        check(0.590670459112064, r.normal());
    }

    @Test void malformedParametersAndDegenerateKernelsFailExplicitly() {
        var r = new PrsCsRandom(7);
        assertThrows(IllegalArgumentException.class, () -> new PrsCsRandom(-1));
        assertThrows(IllegalArgumentException.class, () -> new PrsCsRandom(0x1_0000_0000L));
        for (double bad : new double[]{-1, 0, Double.NaN, Double.POSITIVE_INFINITY}) {
            assertThrows(IllegalArgumentException.class, () -> r.gamma(bad, 1));
            assertThrows(IllegalArgumentException.class, () -> r.gamma(1, bad));
            assertThrows(IllegalArgumentException.class, () -> r.gig(0.5, bad, 1));
            assertThrows(IllegalArgumentException.class, () -> r.gig(0.5, 1, bad));
        }
        assertThrows(IllegalArgumentException.class, () -> r.gig(Double.NaN, 2, 1));
        assertThrows(ArithmeticException.class, () -> r.gig(0, 2, Double.MAX_VALUE));
        assertThrows(ArithmeticException.class, () -> r.gig(0.5, 1e-200, 1e-200));
    }
}
