/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.math.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.ProteinScoreTies.*;
import static org.jlinalg.cli.ProteinScoreTies.Match.*;

class ProteinScoreTiesTest {
    private static final MathContext FIVE = new MathContext(5, RoundingMode.HALF_EVEN);
    private static Observation row(boolean d, String q) { return new Observation(d,new BigDecimal(q)); }

    @Test void p144Ratios() {
        assertEquals(new BigDecimal("0.00012413"),ratio(1,8056,FIVE));
        assertEquals(new BigDecimal("0.00012412"),ratio(1,8057,FIVE));
        assertEquals(new BigDecimal("0.0099131"),ratio(89,8978,FIVE));
        assertNull(ratio(0,0,FIVE));
        assertEquals(NO_Q,check(List.of(new Observation(false,null)),1,2,FIVE));
    }

    @Test void oneOrderMustExplainBothRows() {
        // Starting at 0/2, forward then reverse gives 0, 1/3. Reverse then forward gives 1/2, 1/3.
        var target = row(false,"0");
        var decoy = row(true,"0.5");
        assertEquals(MISMATCH,check(List.of(target,decoy),0,2,FIVE));
        assertEquals(WITHIN_TIE,check(List.of(row(true,"0.33333"),target),0,2,FIVE));
        assertEquals(WITHIN_TIE,check(List.of(row(false,"0.33333"),decoy),0,2,FIVE));
        assertEquals(MISMATCH,check(List.of(row(true,"0.33333"),row(false,"0.33333")),0,2,FIVE));
    }

    @Test void singleClassTiesPreserveMultiplicity() {
        var a = row(false,"0.25");
        var b = row(false,"0.2");
        assertEquals(WITHIN_TIE,check(List.of(b,a),1,3,FIVE));
        assertEquals(MISMATCH,check(List.of(b,b),1,3,FIVE));
        assertEquals(EXACT,check(Collections.nCopies(500,row(false,"0.00")),0,0,FIVE));
        assertEquals(WITHIN_TIE,check(List.of(row(true,"0.5"),row(true,"0.25")),0,4,FIVE));
        assertEquals(UNRESOLVED,check(List.of(row(true,"0.5")),0,0,FIVE));
    }

    @Test void unresolvedAndRoundedCases() {
        var large = new ArrayList<>(Collections.nCopies(MAX_MIXED,row(false,"0.25")));
        large.add(row(true,"0.25"));
        assertEquals(UNRESOLVED,check(large,10,40,FIVE));
        assertEquals(EXACT,check(List.of(row(false,"0.12")),1,7,new MathContext(2,RoundingMode.HALF_EVEN)));
        assertEquals(MISMATCH,check(List.of(row(false,"0.12")),1,7,FIVE));
        assertEquals(EXACT,check(List.of(row(false,"0.10000"),row(true,"0.10")),1000000,10000000,FIVE));
    }
}
