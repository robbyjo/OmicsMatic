/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.coloc;

import java.math.BigDecimal;
import java.math.BigInteger;
import java.util.Arrays;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.coloc.PeptideColocalization.*;
import static org.jlinalg.coloc.PeptideColocalization.Hypothesis.*;

class PeptideColocalizationTest {
    private static Hypothesis most(String s) {
        return winner(Arrays.stream(s.split(" ")).map(BigDecimal::new).toArray(BigDecimal[]::new));
    }

    @Test void mostLikelyAcrossAllFiveWithNoThreshold() {
        assertEquals(H0,most(".3 .2 .1 .19 .21"));
        assertEquals(H1,most(".2 .3 .1 .19 .21"));
        assertEquals(H2,most(".1 .1 .4 .2 .2"));
        assertEquals(H3,most("0 0 0 .50000000000000001 .49999999999999999"));
        assertEquals(H4,most(".2 .2 .19 .2 .21"));
        assertThrows(IllegalArgumentException.class, () -> most(".2 .2 .2 .2 .2"));
        assertThrows(IllegalArgumentException.class, () -> most(".8 .9"));
        assertThrows(IllegalArgumentException.class, () -> most("0 0 0 .1 .8"));
        assertThrows(IllegalArgumentException.class, () -> most("0 0 0 -.1 1.1"));
    }

    @Test void denominatorIncludesAllHypothesesAndCannotOverflowLong() {
        Totals t = new Totals();
        assertThrows(IllegalStateException.class,t::either);
        assertThrows(IllegalArgumentException.class,() -> t.add(H0,0));
        for (var h: Hypothesis.values()) t.add(h,Long.MAX_VALUE);
        assertEquals(5,t.peptides());
        assertEquals(BigInteger.valueOf(Long.MAX_VALUE).multiply(BigInteger.valueOf(5)),t.total());
        assertEquals(new BigDecimal("0.2"),t.fraction(H4));
        assertEquals(new BigDecimal("0.4"),t.either());
    }

    @Test void replicationUsesExactJointCutoffAndH4() {
        assertTrue(passes(H4,new BigDecimal("2.52525252525252525252e-11")));
        assertFalse(passes(H4,new BigDecimal("2.52525252525252525253e-11")));
        assertTrue(passes(H4,BigDecimal.ZERO));
        assertFalse(passes(H3,BigDecimal.ZERO));
        assertThrows(IllegalArgumentException.class,() -> passes(H4,new BigDecimal("-1e-99")));
    }
}
