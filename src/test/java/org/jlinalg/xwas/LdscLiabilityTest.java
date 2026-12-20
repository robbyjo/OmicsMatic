/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.xwas;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class LdscLiabilityTest {
    @Test void publicNealeTopline100240() {
        var scale = LdscLiability.binary(0.70620491181675, 0.70620491181675);
        var r = scale.heritability(0.0534844844678304, 0.0160749433832876);
        assertEquals(0.0935662295953591, r.value(), 1e-14);
        assertEquals(0.0281216479563853, r.standardError(), 1e-14);
    }

    @Test void balancedTraitAndMixedCovariance() {
        var a = LdscLiability.binary(.5,.5);
        var b = LdscLiability.quantitative();
        assertEquals(Math.PI / 2, a.factor(), 1e-14);
        var g = a.covariance(b, -.25, .08);
        assertEquals(-.25 * Math.sqrt(Math.PI / 2), g.value(), 1e-14);
        assertEquals(.08 * Math.sqrt(Math.PI / 2), g.standardError(), 1e-14);
        assertEquals(g, b.covariance(a, -.25, .08));
        assertEquals(new LdscLiability.Estimate(1.2, 0), b.heritability(1.2, 0));
    }

    @Test void unequalPrevalencesLeaveCorrelationInvariant() {
        var a = LdscLiability.binary(.4, .003);
        var b = LdscLiability.binary(.1, .15);
        double g = a.covariance(b, -.05, .01).value();
        double v = a.heritability(.2,.04).value() * b.heritability(.4,.03).value();
        assertEquals(-.05 / Math.sqrt(.2 * .4), g / Math.sqrt(v), 1e-14);
        assertEquals(a.factor(), LdscLiability.binary(.6,.997).factor(), 1e-13);
        assertTrue(LdscLiability.binary(.25,1e-30).factor() > 0);
    }

    @Test void rejectUndefinedScalesAndLostPrecision() {
        for (double x : new double[]{0,1,-.1,1.01,Double.POSITIVE_INFINITY,Double.NaN}) {
            assertThrows(IllegalArgumentException.class, () -> LdscLiability.binary(x,.01));
            assertThrows(IllegalArgumentException.class, () -> LdscLiability.binary(.01,x));
        }
        var a = LdscLiability.binary(.5,.5);
        assertThrows(IllegalArgumentException.class, () -> a.heritability(Double.MAX_VALUE,.01));
        assertThrows(IllegalArgumentException.class, () -> a.covariance(a,0,-.5));
        assertThrows(IllegalArgumentException.class, () -> a.heritability(Double.NaN,.1));
        assertThrows(IllegalArgumentException.class, () -> LdscLiability.binary(.5,.0001)
                .heritability(Double.MIN_VALUE,.1));
    }
}
