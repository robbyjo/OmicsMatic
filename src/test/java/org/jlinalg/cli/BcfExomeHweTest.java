/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class BcfExomeHweTest {
    private final BcfExomeHwe hwe = new BcfExomeHwe();

    @Test void absentAlleleOrNoDiploidsUsesPluginDefault() {
        assertEquals(1.0, hwe.test(0, 0, 0));
        assertEquals(1.0, hwe.test(500_000, 0, 0));
        assertEquals(1.0, hwe.test(0, 0, 500_000));
        assertEquals(1.0, hwe.test(490_000, 1, 0));
    }

    @Test void returnsTheStoredFloatAndIsInvariantToAlleleOrder() {
        // Conditional exact fractions for small even and odd allele counts.
        assertEquals((double) (float) (1.0 / 9), hwe.test(4, 0, 1));
        assertEquals((double) (float) (1.0 / 9), hwe.test(1, 0, 4));
        assertEquals((double) (float) (23.0 / 63), hwe.test(2, 1, 2));
        assertEquals((double) (float) (37.0 / 77), hwe.test(2, 2, 2));
    }

    @Test void tiedBoundaryIsIncludedWithoutInflatingNearlyEqualMasses() {
        // h=2 and h=4 are tied modes with four rare alleles in six calls.
        assertEquals(1.0, hwe.test(3, 2, 1));
        assertEquals(1.0, hwe.test(2, 4, 0));
        // A tolerance would admit the other tail boundary and return about 0.384.
        assertEquals(0.22699354588985443, hwe.test(155, 30, 3));
    }

    @Test void floatSubnormalThenUnderflowAndWorkspaceReuse() {
        assertEquals((double) Float.MIN_VALUE, hwe.test(75, 0, 75));
        assertEquals(0.0, hwe.test(100, 0, 100));
        assertEquals(0.0, hwe.test(125_000, 0, 125_000));
        assertEquals(0.0, hwe.test(0, 250_000, 0));
        assertEquals((double) (float) (1.0 / 9), hwe.test(4, 0, 1));
    }

    @Test void adjacentAttainableCountsStraddleStudyThresholdAtBiobankScale() {
        double low = hwe.test(118_830, 232_158, 118_830);
        double high = hwe.test(118_829, 232_160, 118_829);
        assertEquals(9.978623042268607e-16, low);
        assertEquals(1.046441020180434e-15, high);
        assertTrue(low < 1e-15 && high > 1e-15);
        assertEquals(9.891692050891898e-16, hwe.test(334_330, 106_340, 9_330));
        assertEquals(1.094825447951731e-15, hwe.test(9_329, 106_342, 334_329));
    }

    @Test void invalidCountsCannotWrapOrMasqueradeAsMonomorphic() {
        assertThrows(IllegalArgumentException.class, () -> hwe.test(1, -1, 0));
        assertThrows(IllegalArgumentException.class, () -> hwe.test(-1, 0, 1));
        assertThrows(IllegalArgumentException.class, () -> hwe.test(0, 0, -1));
        assertThrows(IllegalArgumentException.class, () -> hwe.test(Integer.MAX_VALUE, 0, 0));
    }
}
