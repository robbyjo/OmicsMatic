/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.util.ArrayList;
import java.util.List;
import org.jlinalg.cli.HumanFragmentScore.Ion;
import org.junit.jupiter.api.Test;

class HumanFragmentScoreTest {
    private static final Ion B = new Ion('b', 1, 1, 100);
    private static final Ion Y = new Ion('y', 1, 1, 200);

    @Test void naturalLogOfEachSeriesFactorialAndSummedIntensities() {
        var ions = List.of(Y, new Ion('b', 2, 1, 180), B, new Ion('y', 3, 2, 150),
                new Ion('b', 1, 2, 50.5));
        var result = HumanFragmentScore.score(new double[]{50.5, 100, 110, 150, 180, 200},
                new double[]{2, 3, 999, 7, 5, 4}, ions, 0.04, false);
        assertEquals("OK", result.status());
        assertTrue(result.scored());
        assertEquals(3, result.bCount());
        assertEquals(2, result.yCount());
        assertEquals(10, result.bIntensity());
        assertEquals(11, result.yIntensity());
        assertEquals(Math.log(6 * 2 * 10 * 11), result.score(), 1e-13);
        assertEquals(5, result.hits().size());
        assertEquals(2, result.hits().get(0).ion().charge());
        assertEquals(3, result.hits().get(2).peakIndex());
        assertTrue(result.hits().stream().allMatch(HumanFragmentScore.Hit::unique));
        assertThrows(UnsupportedOperationException.class, () -> result.hits().clear());
    }

    @Test void ppmWindowAndErrorUseObservedMassAndRetainSignedResiduals() {
        // At observed 1000 the window is exactly [999,1001]. A theoretical denominator drops 999.
        var lower = new Ion('b', 1, 1, 999);
        var upper = new Ion('y', 3, 2, 2002);
        var outside = new Ion('y', 7, 2, Math.nextUp(1001.0));
        var r = HumanFragmentScore.score(new double[]{1000, 2000}, new double[]{1, 4},
                List.of(outside, upper, lower), 1000, true);
        assertEquals("OK", r.status());
        assertEquals(2, r.hits().size());
        assertEquals(lower, r.hits().get(0).ion());
        assertEquals(1, r.hits().get(0).errorDa(), 0);
        assertEquals(1000, r.hits().get(0).errorPpm(), 1e-10);
        assertEquals(-2, r.hits().get(1).errorDa(), 0);
        assertEquals(-1000, r.hits().get(1).errorPpm(), 1e-10);
        assertEquals(2000, r.hits().get(1).observedMz());
        assertEquals(4, r.hits().get(1).intensity());
    }

    @Test void inclusiveDaltonEdgesAndNoIntensityFloor() {
        var ions = List.of(new Ion('b', 3, 1, 100 - 0.04), new Ion('y', 3, 1, 200 + 0.04),
                new Ion('b', 4, 1, Math.nextDown(100 - 0.04)));
        var r = HumanFragmentScore.score(new double[]{100, 200}, new double[]{0.25, 0.5}, ions, 0.04, false);
        assertEquals(2, r.hits().size());
        assertEquals(Math.log(0.125), r.score(), 1e-14);
    }

    @Test void tiesDoNotCreateAnArbitraryWinningSeries() {
        var y2 = new Ion('y', 2, 1, 300);
        var b2 = new Ion('b', 2, 1, 300);
        double[] mass = {100, 200, 300};
        double[] intensity = {3, 4, 999};
        var all = HumanFragmentScore.score(mass, intensity, List.of(y2, Y, B, b2), 5, true);
        assertEquals("AMBIGUOUS", all.status());
        assertFalse(all.scored());
        assertTrue(Double.isNaN(all.score()));
        assertEquals(4, all.hits().size());
        assertEquals(2, all.hits().get(2).peakCandidates());
        assertEquals(1, all.hits().get(2).ionCandidates());
        assertEquals(b2, all.hits().get(2).ion());
        assertEquals(y2, all.hits().get(3).ion());
        var only = HumanFragmentScore.score(mass, intensity, List.of(b2, Y, y2, B), 5, true, true);
        assertEquals(all.hits(), only.hits());
        assertEquals("UNIQUE_ONLY", only.status());
        assertTrue(only.scored());
        assertEquals(Math.log(12), only.score(), 1e-14);
        assertEquals(1, only.bCount());
        assertEquals(1, only.yCount());
    }

    @Test void oneIonWithMultiplePeaksDoesNotReuseTheMostIntenseOrClosestPeak() {
        double[] mz = {100, 100.01, 200};
        double[] intensity = {1, 50, 2};
        var r = HumanFragmentScore.score(mz, intensity, List.of(B, Y), 0.04, false, true);
        assertEquals("MISSING_B", r.status());
        assertEquals(2, r.hits().get(1).ionCandidates());
        assertEquals(1, r.hits().get(1).peakCandidates());
        assertEquals(0, r.bIntensity());
        assertEquals(1, r.yCount());
        assertFalse(r.scored());
        assertEquals("AMBIGUOUS", HumanFragmentScore.score(mz, intensity, List.of(B, Y), 0.04, false).status());
    }

    @Test void overlappingChainRemainsUnassigned() {
        // 100 matches two ions, 100.06 matches only the second. Neither endpoint pair is isolated.
        var r = HumanFragmentScore.score(new double[]{100, 100.06}, new double[]{2, 5},
                List.of(B, new Ion('y', 2, 1, 100.03)), 0.04, false, true);
        assertEquals("NO_MATCH", r.status());
        assertFalse(r.scored());
        assertEquals(3, r.hits().size());
        assertTrue(r.hits().stream().noneMatch(HumanFragmentScore.Hit::unique));
    }

    @Test void missingSeriesAndEmptySpectraHaveNoPseudocount() {
        var missing = HumanFragmentScore.score(new double[]{100}, new double[]{4}, List.of(B, Y), 5, true);
        assertEquals("MISSING_Y", missing.status());
        assertFalse(missing.scored());
        assertTrue(Double.isNaN(missing.score()));
        var empty = HumanFragmentScore.score(new double[0], new double[0], List.of(B, Y), 5, true);
        assertEquals("NO_MATCH", empty.status());
        assertTrue(empty.hits().isEmpty());
        assertFalse(empty.scored());
    }

    @Test void avoidsOverflowingFactorialOrIntensityProducts() {
        var ions = new ArrayList<Ion>();
        double[] mz = new double[201], intensity = new double[201];
        double expected = 0;
        for (int i = 0; i < mz.length; i++) {
            mz[i] = i + 101;
            intensity[i] = 1e200;
            ions.add(new Ion(i < 200 ? 'b' : 'y', i + 1, 1, mz[i]));
            if (i < 200) expected += Math.log(i + 1);
        }
        var r = HumanFragmentScore.score(mz, intensity, ions, 0.01, false);
        assertTrue(r.scored());
        assertEquals(expected + Math.log(200) + 400 * Math.log(10), r.score(), 1e-9);
    }

    @Test void rejectInvalidPeaksToleranceAndIonIdentities() {
        for (double bad : new double[]{Double.NaN, Double.POSITIVE_INFINITY, -1, 0}) {
            assertThrows(IllegalArgumentException.class, () -> new Ion('b', 1, 1, bad));
            assertThrows(IllegalArgumentException.class,
                    () -> HumanFragmentScore.score(new double[]{bad}, new double[]{2}, List.of(B), 1, false));
            assertThrows(IllegalArgumentException.class,
                    () -> HumanFragmentScore.score(new double[]{2}, new double[]{bad}, List.of(B), 1, false));
            assertThrows(IllegalArgumentException.class,
                    () -> HumanFragmentScore.score(new double[]{2}, new double[]{1}, List.of(B), bad, false));
        }
        assertThrows(IllegalArgumentException.class, () -> new Ion('c', 1, 1, 100));
        assertThrows(IllegalArgumentException.class, () -> new Ion('b', 0, 1, 100));
        assertThrows(IllegalArgumentException.class, () -> new Ion('y', 1, 0, 100));
        assertThrows(IllegalArgumentException.class, () -> HumanFragmentScore.score(
                new double[]{100}, new double[]{2}, List.of(B, new Ion('b', 1, 1, 101)), 1, false));
        assertThrows(IllegalArgumentException.class, () -> HumanFragmentScore.score(
                new double[]{100}, new double[0], List.of(B), 1, false));
        for (double second : new double[]{100, 99}) {
            assertThrows(IllegalArgumentException.class, () -> HumanFragmentScore.score(
                    new double[]{100, second}, new double[]{1, 2}, List.of(B), 1, false));
        }
        assertThrows(IllegalArgumentException.class, () -> HumanFragmentScore.score(
                new double[]{100, 150}, new double[]{Double.MAX_VALUE, Double.MAX_VALUE},
                List.of(B, new Ion('b', 2, 1, 150)), 0.04, false));
    }
}
