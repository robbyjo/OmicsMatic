/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import static org.junit.jupiter.api.Assertions.*;

import org.jlinalg.stats.SeuratCellCycle.Assignment;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

class SeuratCellCycleTest {
    @ParameterizedTest
    @CsvSource({"-2,-1,G1", "-1,-1,G1", "-1,0,G2M", "0,-1,S", "0,0,Undecided",
            "0,-0.0,Undecided", "1,1,Undecided", "1,1.0000000000000002,G2M", "2,1,S"})
    void matchesBoundaryRules(double s, double g2m, String expected) {
        var call = new Assignment(s, g2m);
        assertEquals(expected, call.phase());
        assertEquals(s - g2m, call.difference());
    }

    @Test void rejectsNonfiniteValuesAndUnrepresentableContrasts() {
        assertThrows(IllegalArgumentException.class, () -> new Assignment(Double.NaN, 0));
        assertThrows(IllegalArgumentException.class, () -> new Assignment(0, Double.POSITIVE_INFINITY));
        assertThrows(IllegalArgumentException.class, () -> new Assignment(Double.MAX_VALUE, -Double.MAX_VALUE));
    }

    @Test void scoresBothSignaturesTogetherWithSharedGenesAndUnequalLengths() {
        double[][] counts = new double[40][7];
        for (int i = 0; i < counts.length; i++)
            for (int c = 0; c < 7; c++) counts[i][c] = Math.log1p(i * c + (i + c) % 3);
        int[] s = {37, 6, 17, 32}, g2m = {7, 17, 39};
        double[][] expected = SeuratModuleScore.score(counts, new int[][] {s, g2m}, 4, 3, 73).scores();
        Assignment[] calls = SeuratCellCycle.score(counts, s, g2m, 4, null, 73);
        assertEquals(7, calls.length);
        for (int i = 0; i < calls.length; i++) {
            assertEquals(expected[0][i], calls[i].sScore());
            assertEquals(expected[1][i], calls[i].g2mScore());
        }
        assertArrayEquals(calls, SeuratCellCycle.score(counts, s, g2m, 4, 3, 73));
        assertThrows(IllegalArgumentException.class,
                () -> SeuratCellCycle.score(counts, s, new int[] {0, 1, 1}, 4, null, 73));
        assertThrows(IllegalArgumentException.class,
                () -> SeuratCellCycle.score(counts, new int[] {3}, g2m, 4, null, 73));
    }
}
