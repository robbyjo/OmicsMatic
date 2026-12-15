/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class MilopyAnnotationTest {
    private MilopyCounts.Result votes(List<String> labels, List<String> levels) {
        return MilopyCounts.count(4, new int[]{0, 2, 4, 6, 7},
            new int[]{0, 2, 0, 1, 1, 2, 2}, labels, levels);
    }

    @Test void sortedAndCategoricalLabelsSelectTheFirstMaximum() {
        List<String> cellLabels = Arrays.asList("Z", "A", "B", null);
        var sorted = MilopyAnnotation.fromCounts("0.1.1", votes(cellLabels, null));
        assertEquals(List.of("A", "B", "Z"), sorted.labels());
        assertArrayEquals(new int[]{0, 0, 1, 0}, sorted.winnerIndices());
        var ordered = MilopyAnnotation.fromCounts("0.1.1", votes(cellLabels, List.of("unused", "Z", "A", "B")));
        assertArrayEquals(new int[]{1, 2, 1, 0}, ordered.winnerIndices());
        assertArrayEquals(new double[]{.5, .5, .5, 0}, ordered.winnerFractions());
        assertArrayEquals(new long[]{2, 2, 2, 0}, ordered.labeledMemberships());
        assertEquals(0.0, ordered.fraction(0, 0));
        assertEquals(0.5, ordered.fraction(0, 1));
        assertEquals(0.5, ordered.fraction(0, 2));
        assertEquals(0.0, ordered.fraction(0, 3));
    }

    @Test void denseAndSparseDivisionPreserveTheOriginalEmptyRow() {
        var counts = votes(Arrays.asList("X", null, null, null), List.of("unused", "X"));
        for (String edition : List.of("0.0.999", "0.1.1")) {
            for (String scipy : List.of("1.8.1", "1.10.1")) {
                var result = MilopyAnnotation.fromCounts(edition, scipy, counts);
                assertArrayEquals(new int[]{1, -1, 1, -1}, result.winnerIndices());
                assertArrayEquals(new double[]{1, Double.NaN, 1, Double.NaN}, result.winnerFractions());
                assertTrue(Double.isNaN(result.fraction(1, 0)));
                assertTrue(Double.isNaN(result.fraction(1, 1)));
            }
        }
        var newer = MilopyAnnotation.fromCounts("0.1.1", "1.11.4", counts);
        assertArrayEquals(new int[]{1, 0, 1, 0}, newer.winnerIndices());
        assertEquals(0.0, newer.fraction(1, 0));
        assertEquals(0.0, newer.fraction(1, 1));
        assertTrue(Double.isNaN(MilopyAnnotation.fromCounts("0.0.999", counts).fraction(1, 0)));
        assertEquals(0.0, MilopyAnnotation.fromCounts("0.1.1", counts).fraction(1, 0));
    }

    @Test void labeledWeightsDetermineDenominatorsIndependentlyOfMissingMembers() {
        var counts = MilopyCounts.count(2, new int[]{0, 2, 4, 5, 6},
            new int[]{0, 1, 0, 1, 1, 0}, new int[]{3, 5, 3, 1, 3, 8}, Arrays.asList("Z", "A", "Z", null),
            List.of("A", "Z"));
        var result = MilopyAnnotation.fromCounts("0.0.999", counts);
        assertArrayEquals(new long[]{6, 9}, result.labeledMemberships());
        assertArrayEquals(new int[]{0, 1}, result.winnerIndices());
        assertArrayEquals(new double[]{.5, 8.0 / 9}, result.winnerFractions());
        assertEquals(1.0 / 9, result.fraction(1, 0));
    }

    @Test void floatMembershipReplaysTheDenseAndSparseDivisionAtTheOriginalPrecision() {
        var counts = MilopyCounts.count(1, new int[]{0, 1, 2}, new int[]{0, 0},
            new int[]{3, 4}, List.of("A", "B"), null);
        var dense = MilopyAnnotation.fromCounts("0.1.1", "1.8.1", "float32", counts);
        var sparse = MilopyAnnotation.fromCounts("0.1.1", "1.11.4", "float32", counts);
        assertEquals((double)(3f / 7f), dense.fraction(0, 0));
        assertEquals((double)(3f * (1f / 7f)), sparse.fraction(0, 0));
        assertNotEquals(dense.fraction(0, 0), sparse.fraction(0, 0));
        assertEquals((double)(4f / 7f), dense.winnerFractions()[0]);
        var large = MilopyCounts.count(1, new int[]{0, 1}, new int[]{0},
            new int[]{(1 << 24) + 1}, List.of("A"), null);
        assertThrows(IllegalArgumentException.class,
            () -> MilopyAnnotation.fromCounts("0.1.1", "1.8.1", "float32", large));
        assertEquals(1.0, MilopyAnnotation.fromCounts("0.1.1", "1.8.1", "float64", large).fraction(0, 0));
    }

    @Test void missingCategoriesAndIncompatibleRuntimesHaveExplicitActions() {
        var none = MilopyCounts.count(1, new int[]{0, 0}, new int[]{}, Arrays.asList((String)null), null);
        assertThrows(IllegalArgumentException.class, () -> MilopyAnnotation.fromCounts("0.1.1", none));
        assertTrue(assertThrows(IllegalArgumentException.class,
            () -> MilopyAnnotation.fromCounts("0.0.999", "1.11.4", none)).getMessage().contains("--scipy-version 1.8.1"));
        assertThrows(IllegalArgumentException.class, () -> MilopyAnnotation.fromCounts("0.1.0", none));
        assertThrows(IllegalArgumentException.class, () -> MilopyAnnotation.fromCounts("0.1.1", "1.12", none));
        var empty = MilopyCounts.count(0, new int[]{0}, new int[]{}, List.of(), List.of("unused"));
        assertEquals(0, MilopyAnnotation.fromCounts("0.1.1", empty).winnerIndices().length);
    }
}
