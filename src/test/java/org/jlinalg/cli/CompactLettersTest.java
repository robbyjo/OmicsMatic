/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;

final class CompactLettersTest {
    private static final double ALPHA = 0.05;

    private static double[][] family(int size, double value) {
        double[][] p = new double[size][size];
        for (int i = 0; i < size; i++) {
            Arrays.fill(p[i], value);
            p[i][i] = 1;
        }
        return p;
    }

    @Test void thresholdIsStrictAndAnIntermediateGroupCanShareBothLetters() throws IOException {
        double[][] p = family(3, ALPHA);
        assertEquals(List.of("a", "a", "a"), CompactLetters.assign(p, ALPHA));
        p[0][2] = p[2][0] = Math.nextDown(ALPHA);
        assertEquals(List.of("a", "ab", "b"), CompactLetters.assign(p, ALPHA));
        assertEquals(Math.nextDown(ALPHA), p[0][2]);
    }

    @Test void absorbsSubsetsAndOrdersGroupsByInputPosition() throws IOException {
        double[][] p = family(4, 1);
        p[0][1] = p[1][0] = 0;
        p[1][2] = p[2][1] = 0;
        assertEquals(List.of("a", "b", "a", "ab"), CompactLetters.assign(p, ALPHA));
    }

    @Test void resolvesTiesBySuccessiveMembersAndKeepsAllColumnsWithoutSweeping() throws IOException {
        double[][] p = family(6, 1);
        for (int i = 0; i < p.length; i += 2) p[i][i + 1] = p[i + 1][i] = 0;
        assertEquals(List.of("abcd", "efgh", "abef", "cdgh", "aceg", "bdfh"),
                CompactLetters.assign(p, ALPHA));
    }

    @Test void usesLowercaseThenUppercaseThenRepeatedDotPrefixes() throws IOException {
        var letters = CompactLetters.assign(family(106, 0), ALPHA);
        assertEquals(List.of("z", "A"), letters.subList(25, 27));
        assertEquals(List.of("Z", ".a", ".b"), letters.subList(51, 54));
        assertEquals(List.of(".Z", "..a", "..b"), letters.subList(103, 106));
    }

    @Test void reconstructsEveryPairForAllFiveGroupSignificancePatterns() throws IOException {
        double[][] p = family(5, 1);
        for (int mask = 0; mask < 1 << 10; mask++) {
            int bit = 1;
            for (int i = 0; i < p.length; i++) {
                for (int j = i + 1; j < p.length; j++) {
                    p[i][j] = p[j][i] = (mask & bit) == 0 ? 1 : 0;
                    bit <<= 1;
                }
            }
            var letters = CompactLetters.assign(p, ALPHA);
            for (int i = 0; i < p.length; i++) {
                String left = letters.get(i);
                assertFalse(left.isEmpty());
                for (int j = i + 1; j < p.length; j++) {
                    String right = letters.get(j);
                    boolean shared = left.chars().anyMatch(c -> right.indexOf(c) >= 0);
                    assertEquals(p[i][j] >= ALPHA, shared, "pattern " + mask + ", pair " + i + "," + j);
                }
            }
        }
    }

    @Test void rejectsInvalidThresholdsAndIncompleteOrInvalidFamilies() {
        for (double alpha : new double[]{0, 1, -1, 1.1, Double.NaN, Double.POSITIVE_INFINITY})
            assertThrows(IOException.class, () -> CompactLetters.assign(family(2, 1), alpha));
        for (double[][] p : new double[][][]{null, {}, {{1}}, family(257, 1), {null, {1, 1}},
                {{1, 1}, {1}}, {{1, .2}, {.3, 1}}, {{0, 1}, {1, 1}}})
            assertThrows(IOException.class, () -> CompactLetters.assign(p, ALPHA));
        for (double value : new double[]{Double.NaN, Double.NEGATIVE_INFINITY, -.01, 1.01})
            assertThrows(IOException.class, () -> CompactLetters.assign(family(2, value), ALPHA));
    }

    @Test void stopsBeforeAnExponentialDisplayCanExhaustMemory() {
        double[][] p = family(26, 1);
        for (int i = 0; i < p.length; i += 2) p[i][i + 1] = p[i + 1][i] = 0;
        var error = assertThrows(IOException.class, () -> CompactLetters.assign(p, ALPHA));
        assertTrue(error.getMessage().contains("limit"));
    }
}
