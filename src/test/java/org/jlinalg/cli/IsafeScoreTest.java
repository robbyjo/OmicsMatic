/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;

class IsafeScoreTest {
    private static final double TOLERANCE = 2e-14;

    private static byte[][] panel(String... sites) {
        byte[][] matrix = new byte[sites.length][];
        for (int i = 0; i < sites.length; i++) {
            matrix[i] = new byte[sites[i].length()];
            for (int j = 0; j < matrix[i].length; j++) matrix[i][j] = (byte) (sites[i].charAt(j) - '0');
        }
        return matrix;
    }

    // Expected values were computed with the authors' unmodified v1.1.1 classes.
    private static byte[][] comparisonPanel() {
        return panel("11011000", "10110001", "11011000", "11110111", "10100000", "01101000",
                "11100010", "00000011", "01001000", "00010010", "00001000", "11100011");
    }

    @Test void completeRegionSafeReportsCompetitionRanksAndSingletons() {
        List<IsafeScore.SafeRow> result = IsafeScore.safe(comparisonPanel());
        assertArrayEquals(new int[]{4,4,4,7,3,8,1,11,9,10,12,2},
                result.stream().mapToInt(IsafeScore.SafeRow::rank).toArray());
        var best = result.get(6);
        assertEquals(6, best.marker());
        assertEquals(.6341463414634146, best.phi(), TOLERANCE);
        assertEquals(.5, best.kappa());
        assertEquals(.2682926829268293, best.score(), TOLERANCE);
        assertEquals(.125, result.get(10).frequency());
        assertEquals(-.11984239388097447, result.get(10).score(), TOLERANCE);
    }

    @Test void integratedWeightsDependOnLeadersBeforeTheStrictFrequencyFilter() {
        var result = IsafeScore.integrated(comparisonPanel(), 5, 2, 1, 3, .875);
        assertArrayEquals(new int[]{3,4,6}, result.leaders());
        assertArrayEquals(new double[]{.13475414455052157,0,.44776204546656834,.4174838099829102},
                result.weights(), TOLERANCE);
        assertArrayEquals(new double[]{.19245715740215275,0,.1961329157237071,.1911544461196091},
                result.psi()[0], TOLERANCE);
        assertArrayEquals(new int[]{1,4,5,6,7,9}, result.rows().stream().mapToInt(IsafeScore.Row::marker).toArray());
        assertArrayEquals(new int[]{2,1,2,1,2,2}, result.rows().stream().mapToInt(IsafeScore.Row::tier).toArray());
        assertArrayEquals(new double[]{.08395409585409679,.12671509381137197,.2049763538778732,
                .5838308796121545,.011082040923031939,.011082040923031939},
                result.rows().stream().mapToDouble(IsafeScore.Row::score).toArray(), TOLERANCE);
        assertFalse(result.zeroWeight());
    }

    @Test void tiedLocalScoresKeepFirstMarkerAndOmitEndAlignedWindow() {
        var result = IsafeScore.integrated(panel("1100","1100","1100","1100","1100","1100"),2,2,1,1,1);
        assertArrayEquals(new int[]{0,2}, result.leaders());
        assertEquals(2, result.weights().length);
        assertEquals(1, result.rows().get(0).score(), TOLERANCE);
        assertEquals(.5, result.rows().get(0).frequency());
        assertThrows(IllegalArgumentException.class, () -> IsafeScore.integrated(panel("10","01"),2,1,1,1,1));
    }

    @Test void zeroWindowWeightProducesUndefinedIntegratedScores() {
        var result = IsafeScore.integrated(panel("1100","0011","1100","0011","1100","0011"),2,2,1,2,1);
        assertTrue(result.zeroWeight());
        assertTrue(Arrays.stream(result.weights()).allMatch(Double::isNaN));
        assertTrue(result.rows().stream().allMatch(row -> Double.isNaN(row.score())));
        assertArrayEquals(new double[]{0,0}, result.psi()[0]);
    }

    @Test void rejectsNonbinaryRaggedAndMonomorphicInputs() {
        for (byte[][] matrix : List.of(panel("110","0010"),panel("112","100"),panel("111","001")))
            assertThrows(IllegalArgumentException.class, () -> IsafeScore.safe(matrix));
        assertThrows(IllegalArgumentException.class, () -> IsafeScore.integrated(comparisonPanel(),3,4,1,1,.95));
        assertThrows(IllegalArgumentException.class, () -> IsafeScore.integrated(comparisonPanel(),1,1,1,1,.95));
        assertThrows(IllegalArgumentException.class, () -> IsafeScore.safe(panel("1100")));
    }

    @Test void emptyRankingTiersFollowOriginalNlargestAndFrequencyComparison() {
        var noLeaders = IsafeScore.integrated(comparisonPanel(),2,1,0,2,1);
        assertEquals(0, noLeaders.leaders().length);
        assertTrue(noLeaders.zeroWeight());
        assertEquals(11, noLeaders.rows().size());
        assertTrue(noLeaders.rows().stream().allMatch(r -> r.tier() == 2 && Double.isNaN(r.score())));
        var onlyLeaders = IsafeScore.integrated(comparisonPanel(),2,1,1,0,2);
        assertEquals(8, onlyLeaders.rows().size());
        assertTrue(onlyLeaders.rows().stream().allMatch(r -> r.tier() == 1));
        assertTrue(IsafeScore.integrated(comparisonPanel(),2,1,1,2,Double.NaN).rows().isEmpty());
    }
}
