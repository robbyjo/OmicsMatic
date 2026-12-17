/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import org.junit.jupiter.api.Test;
import static org.jlinalg.cli.ColocSignalRanking.*;
import static org.junit.jupiter.api.Assertions.*;

class ColocSignalRankingTest {
    private static Pair pair(double h3, double h4) {
        return new Pair("gene", "comparison", 0, 0, 1 - (h3 + h4), 0, 0, h3, h4);
    }

    @Test void rawH4AndOddsBothUseStrictCutoffs() {
        Pair p = pair(0.125, 0.5);
        assertEquals(new Decision("4.0", "0.8", "FAIL"), decide(p, 0.5, 3));
        assertEquals("FAIL", decide(p, 0.4, 4).pass());
        assertEquals("PASS", decide(p, Math.nextDown(0.5), Math.nextDown(4.0)).pass());
        assertEquals("PASS", decide(p, 0, 0).pass());
    }

    @Test void zeroH3DoesNotPassRequiredOddsAndDoesNotOverrideH4Failure() {
        Pair p = pair(0, 0.75);
        assertEquals(new Decision("NA", "1.0", "UNRESOLVED"), decide(p, 0.7, 2));
        assertEquals(new Decision("NA", "1.0", "PASS"), decide(p, 0.7, 0));
        assertEquals("FAIL", decide(p, 0.75, 2).pass());
        assertEquals(new Decision("NA", "NA", "FAIL"), decide(pair(0, 0), 0, 2));
        assertEquals(new Decision("0.0", "0.0", "FAIL"), decide(pair(1, 0), 0, 0));
    }

    @Test void overflowingOddsAreUnresolvedEvenWithPositiveH3() {
        Pair p = pair(Double.MIN_VALUE, 0.9);
        assertEquals(new Decision("NA", "1.0", "UNRESOLVED"), decide(p, 0.8, 5));
        assertEquals("PASS", decide(p, 0.8, 0).pass());
        Pair tiny = pair(1e-200, 2e-200);
        assertEquals(new Decision("2.0", Double.toString(2.0 / 3), "PASS"), decide(tiny, 0, 1));
    }

    @Test void invalidCutoffsCannotDisableFiltering() {
        for (double value : new double[]{Double.NaN, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY, -1}) {
            assertThrows(IllegalArgumentException.class, () -> decide(pair(0, 1), value, 1));
            assertThrows(IllegalArgumentException.class, () -> decide(pair(0, 1), 0, value));
        }
        assertThrows(IllegalArgumentException.class, () -> decide(pair(0, 1), Math.nextUp(1.0), 0));
    }

    @Test void rejectsInvalidHypothesesAndConditionalDistributions() {
        for (double bad : new double[]{Double.NaN, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY,
                -Double.MIN_VALUE, Math.nextUp(1.0)}) {
            assertThrows(IllegalArgumentException.class, () -> new Pair("g", "x", 1, 1, 0, 0, bad, 0, 0));
            assertThrows(IllegalArgumentException.class, () -> validateProbabilities(new double[]{bad}));
        }
        assertThrows(IllegalArgumentException.class, () -> new Pair("g", "x", 1, 1, 0, 0, 0, 0.2, 0.6));
        assertThrows(IllegalArgumentException.class, () -> validateProbabilities(new double[]{1, 1}));
        assertThrows(IllegalArgumentException.class, () -> validateProbabilities(new double[]{}));
        assertThrows(IllegalArgumentException.class, () -> validateProbabilities(null));
    }

    @Test void allowsSmallMassErrorWithoutRenormalizingOrDiscardingTinyValues() {
        for (int sign : new int[]{-1, 1}) {
            double[] p = {0.5, 0.5 + sign * 9e-9, 1e-200};
            double[] original = p.clone();
            validateProbabilities(p);
            assertArrayEquals(original, p);
            p[1] = 0.5 + sign * 1.1e-8;
            assertThrows(IllegalArgumentException.class, () -> validateProbabilities(p));
        }
    }

    @Test void maximaKeepAllExactTiesInGlobalOrderAndOmitIncompleteGroups() {
        Pair a = new Pair("A", "x", 1, 1, 0, 0, 0, 0.25, 0.75);
        Pair b = new Pair("B", "y", 0, 0, 0, 0, 0, 0.5, 0.5);
        Pair low = new Pair("A", "x", 2, 1, 0, 0, 0, 0.25, Math.nextDown(0.75));
        Pair tied = new Pair("A", "x", 1, 2, 0, 0, 0, 0.25, 0.75);
        Pair second = new Pair("A", "z", 1, 1, 0, 0, 0, 0.25, 0.75);
        Pair partial = new Pair("C", "p", 0, 0, 0, 0, 0, 0, 1);
        var rows = List.of(low, a, b, partial, tied, second);
        assertEquals(List.of(a, b, tied, second), maxima(rows, Set.of("C")));
        assertTrue(maxima(rows, Set.of("A", "B", "C")).isEmpty());
        assertTrue(maxima(List.of(), Set.of()).isEmpty());
    }

    @Test void duplicateSignalIdentityIsInvalidEvenInAnotherOrIncompleteGroup() {
        Pair a = new Pair("A", "x", 1, 1, 0, 0, 0, 0.25, 0.75);
        Pair b = new Pair("B", "x", 1, 1, 0, 0, 0, 0.5, 0.5);
        assertThrows(IllegalArgumentException.class, () -> maxima(List.of(a, a), Set.of("A")));
        assertThrows(IllegalArgumentException.class, () -> maxima(List.of(a, b), Set.of()));
    }
}
