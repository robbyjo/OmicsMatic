/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

import static org.junit.jupiter.api.Assertions.*;

class SvimmerTieTest {
    // Expected indices from 64-bit CPython 3.12.3 using the v0.1 coordinate set.
    @ParameterizedTest
    @CsvSource({"2,0","4,2","5,0","8,0","11,10","18,10","19,0","20,0","50,0","76,0",
            "77,56","100,56","250,56","400,84","5000,721","65000,24850","150000,133166"})
    void predictsFirstPairInTiedSet(int count, int expected) {
        int[] starts = new int[count];
        int[] ends = new int[count];
        for (int i = 0; i < count; i++) {
            starts[i] = 100000000 + 37*i;
            ends[i] = starts[i] + 70 + i%13;
        }
        assertEquals(~expected,SvimmerTie.representative(starts,ends));
    }

    @Test void modalPairUsesItsFirstOccurrence() {
        assertEquals(1,SvimmerTie.representative(new int[]{8,8,8,8,9},new int[]{8,9,9,9,10}));
        assertEquals(0,SvimmerTie.representative(new int[]{7,7},new int[]{9,9}));
        assertEquals(0,SvimmerTie.representative(new int[]{7},new int[]{8}));
    }

    @Test void rejectsInconsistentCoordinateArrays() {
        assertThrows(IllegalArgumentException.class, () -> SvimmerTie.representative(new int[0],new int[0]));
        assertThrows(IllegalArgumentException.class, () -> SvimmerTie.representative(new int[1],new int[0]));
    }
}
