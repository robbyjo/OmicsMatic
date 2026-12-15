package org.jlinalg.cli;

import org.junit.jupiter.api.Test;

import java.util.Arrays;
import java.util.List;

import static org.junit.jupiter.api.Assertions.*;

class DecouplerPseudobulkTest {
    private static DecouplerPseudobulk.Accumulator counts(String edition, List<String> genes, List<String> samples,
                                                           List<String> groups, double[][] values) {
        var matrix = new DecouplerPseudobulk.Accumulator(edition, genes, samples, groups);
        for (int cell = 0; cell < values.length; cell++) {
            for (int gene = 0; gene < values[cell].length; gene++) matrix.add(cell, gene, values[cell][gene]);
        }
        return matrix;
    }

    @Test void groupsSortFirstAndQcIncludesZeroCountCells() {
        var m = counts("1.5.0", List.of("z", "a", "removed"), List.of("s2", "s1", "s1", "s2", "s1"),
                List.of("B", "A", "B", "A", "A"), new double[][]{{0,8,0},{3,0,0},{2,4,0},{0,5,0},{0,0,0}});
        var result = m.finish(1, 1, null, null, false, false);
        assertEquals(List.of("a", "z"), result.genes());
        assertEquals(List.of("s1_A", "s2_A", "s1_B", "s2_B"),
                result.profiles().stream().map(DecouplerPseudobulk.Profile::name).toList());
        var profile = result.profiles().get(0);
        assertEquals("s1", profile.sample());
        assertEquals("A", profile.group());
        assertEquals(2, profile.cellCount());
        assertEquals(3, profile.totalCount());
        assertArrayEquals(new double[]{0,3}, profile.values());
        assertArrayEquals(new double[]{0,0.5}, profile.proportions());
    }

    @Test void sampleOnlyUsesUnroundedTotalForFilteringAndRoundToFloatForMatrix() {
        var m = counts("1.4.0", List.of("g"), List.of("one", "one"), null,
                new double[][]{{16_777_216},{1}});
        var out = m.finish(2, 16_777_217, null, null, false, false).profiles().get(0);
        assertNull(out.group());
        assertEquals("one", out.name());
        assertEquals(16_777_217, out.totalCount());
        assertArrayEquals(new double[]{16_777_216}, out.values());
        assertArrayEquals(new double[]{16_777_217}, m.finish(2, 16_777_217, null, null, false, true)
                .profiles().get(0).values());
        assertTrue(m.finish(2, 16_777_218, null, null, false, false).profiles().isEmpty());
    }

    @Test void countInputChecksWholeMatrixAndAlwaysRejectsNonFiniteValues() {
        var m = counts("1.4.0", List.of("b","a"), List.of("x"), null, new double[][]{{0.5,1.5}});
        assertArrayEquals(new double[]{1.5,0.5}, m.finish(-1, -5, null, null, false, false).profiles().get(0).values());
        var fractions = counts("1.5.0", List.of("a"), List.of("x"), null, new double[][]{{1.25}});
        assertThrows(IllegalArgumentException.class, () -> fractions.finish(1, 1, null, null, false, false));
        assertArrayEquals(new double[]{1.25}, fractions.finish(1, 1, null, null, true, false).profiles().get(0).values());
        assertThrows(IllegalArgumentException.class, () -> fractions.add(0, 0, Double.NaN));
        assertThrows(IllegalArgumentException.class, () -> fractions.add(0, 0, Double.POSITIVE_INFINITY));
    }

    @Test void editionChangesSignedCountsOnlyWhenChecksSkipped() {
        for (String edition : List.of("1.4.0", "1.5.0")) {
            var m = counts(edition, List.of("a","b"), List.of("x","x"), null, new double[][]{{-6,1},{1,1}});
            assertThrows(IllegalArgumentException.class, () -> m.finish(1, 3, null, null, false, false));
            var profiles = m.finish(1, 3, null, null, true, false).profiles();
            if (edition.equals("1.4.0")) {
                assertTrue(profiles.isEmpty());
            } else {
                assertEquals(-3, profiles.get(0).totalCount());
                assertArrayEquals(new double[]{-5,2}, profiles.get(0).values());
                assertArrayEquals(new double[]{1,1}, profiles.get(0).proportions());
            }
        }
    }

    @Test void optionalGeneFilterUnionsGroupsAndClipsSampleThresholdWithinEachGroup() {
        var m = counts("1.5.0", List.of("z","y","x"), List.of("s","t","s"), List.of("A","A","B"),
                new double[][]{{2,9,0},{2,0,0},{0,0,8}});
        var out = m.finish(1, 1, 1.0, 99.0, false, false);
        assertEquals(List.of("x","z"), out.genes());
        assertEquals(11, out.profiles().get(0).totalCount());
        assertArrayEquals(new double[]{0,2}, out.profiles().get(0).values());
        assertEquals(List.of("x","y","z"), m.finish(1, 1, 1.0, null, false, false).genes());
    }

    @Test void groupWithoutSurvivorsMakesNumberOfRequiredSamplesZeroForThatGroup() {
        var m = counts("1.5.0", List.of("z","x"), List.of("one","one","two","two","one"),
                List.of("A","A","A","A","B"), new double[][]{{2,0},{2,0},{2,1},{2,0},{1,0}});
        var out = m.finish(2, 1, 1.0, 2.0, false, false);
        assertEquals(List.of("x","z"), out.genes());
        assertEquals(List.of("one_A","two_A"), out.profiles().stream().map(DecouplerPseudobulk.Profile::name).toList());
    }

    @Test void optionalFilteringMayLeaveProfilesWithNoGenes() {
        var m = counts("1.4.0", List.of("z","a"), List.of("s","t"), null, new double[][]{{2,0},{0,4}});
        var out = m.finish(1, 1, 1.0, 2.0, false, false);
        assertTrue(out.genes().isEmpty());
        assertEquals(2, out.profiles().size());
        assertEquals(0, out.profiles().get(1).values().length);
        assertEquals(4, out.profiles().get(1).totalCount());
        assertTrue(m.finish(10, 1000, null, null, false, false).profiles().isEmpty());
    }

    @Test void groupedEmptyFeatureUnionCannotBeMaterializedByEitherRelease() {
        for (String edition : List.of("1.4.0", "1.5.0")) {
            var grouped = counts(edition, List.of("a","b"), List.of("s","t"), List.of("G","G"),
                    new double[][]{{2,0},{0,4}});
            assertThrows(IllegalArgumentException.class, () -> grouped.finish(1, 1, 1.0, 2.0, false, false));
            assertThrows(IllegalArgumentException.class, () -> grouped.finish(9, 1, 1.0, 2.0, false, false));
            var ungrouped = counts(edition, List.of("a","b"), List.of("s","t"), null,
                    new double[][]{{2,0},{0,4}});
            assertTrue(ungrouped.finish(9, 1, 1.0, 2.0, false, false).profiles().isEmpty());
        }
    }

    @Test void sortUsesUnicodeScalarValues() {
        String supplementary = "\uD800\uDC00";
        String bmp = "\uE000";
        var m = counts("1.4.0", List.of(supplementary, bmp), List.of(supplementary, bmp), null,
                new double[][]{{8,2},{1,3}});
        var out = m.finish(1, 1, null, null, false, false);
        assertEquals(List.of(bmp, supplementary), out.genes());
        assertEquals(bmp, out.profiles().get(0).name());
        assertArrayEquals(new double[]{3,1}, out.profiles().get(0).values());
    }

    @Test void ambiguousCartesianNamesAndUnusableCoordinatesFailClearly() {
        assertThrows(IllegalArgumentException.class, () -> new DecouplerPseudobulk.Accumulator(
                "1.5.0", List.of("g"), List.of("a_b","a"), List.of("b_c","c")));
        assertThrows(IllegalArgumentException.class, () -> new DecouplerPseudobulk.Accumulator(
                "1.5.0", List.of("g","g"), List.of("a"), null));
        assertThrows(IllegalArgumentException.class, () -> new DecouplerPseudobulk.Accumulator(
                "2.0", List.of("a"), List.of("b"), null));
        assertThrows(IllegalArgumentException.class, () -> new DecouplerPseudobulk.Accumulator(
                "1.4.0", List.of("a"), Arrays.asList("b", null), null));
        var m = new DecouplerPseudobulk.Accumulator("1.5.0", List.of("a"), List.of("b"), null);
        assertThrows(IllegalArgumentException.class, () -> m.add(0, 1, 1));
    }
}
