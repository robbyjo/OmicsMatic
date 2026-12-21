/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.apache.commons.math3.distribution.NormalDistribution;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class TwinAceDataTest {
    @TempDir Path tmp;
    private static final String HEAD = "pair\ttwin\tzygosity\tfat\tage\tcell\n";
    private static final String COMPLETE = HEAD
            + "m\t2\tMZ\t2\t12\t0.2\n"
            + "d\t1\tDZ\t2\t13\t0.3\n"
            + "m\t1\tMZ\t1\t11\t0.1\n"
            + "d\t2\tDZ\t4\t14\t0.4\n";
    private static final String ALL = COMPLETE
            + "s\t2\tDZ\t0\t15\t0.5\n"
            + "a\t1\tMZ\t5\tNA\t0.6\n"
            + "a\t2\tMZ\t6\t16\t0.7\n"
            + "n\t1\tDZ\tNA\t17\t0.8\n"
            + "n\t2\tDZ\t\t18\t0.9\n";
    private static final String DERIVED = "trait\toperation\tinputs\n";
    private static final List<String> AGE = List.of("age");

    private TwinAceData read(String data, String definitions, List<String> traits, boolean rank, double offset)
            throws IOException {
        Path file = Files.writeString(tmp.resolve("twins.tsv"), data);
        Path derived = definitions == null ? null : Files.writeString(tmp.resolve("defs.tsv"), definitions);
        return TwinAceData.read(file, derived, traits, List.of("age", "cell"), rank, offset);
    }

    @Test void groupsByPairPreservesTwinOrderAndSelectsPerModel() throws IOException {
        var data = read(ALL, null, List.of("fat"), false, 0);
        var full = data.sample("fat", List.of("cell", "age"), false);
        assertEquals(5, full.inputPairs());
        assertEquals(3, full.incompletePairs());
        assertEquals(3, full.omittedPairs());
        assertEquals(0, full.rankedObservations());
        assertArrayEquals(new boolean[]{true, false}, full.mz());
        assertArrayEquals(new double[]{1, 2}, full.y()[0]);
        assertArrayEquals(new double[]{2, 4}, full.y()[1]);
        assertArrayEquals(new double[]{1, .1, 11}, full.x()[0][0]);
        assertArrayEquals(new double[]{1, .4, 14}, full.x()[1][1]);
        var unadjusted = data.sample("fat", List.of(), false);
        assertEquals(2, unadjusted.omittedPairs());
        assertArrayEquals(new double[]{5, 6}, unadjusted.y()[2]);
        assertArrayEquals(new double[]{1}, unadjusted.x()[2][0]);
    }

    @Test void fimlRetainsEitherObservedTwinAndDropsPairsWithoutUsableMeasurements() throws IOException {
        var model = read(ALL + "v\t1\tDZ\t7\t21\t.4\nv\t2\tDZ\tNA\t21\t.4\n",
                null, List.of("fat"), false, 0).sample("fat", AGE, true);
        assertEquals(6, model.inputPairs());
        assertEquals(4, model.incompletePairs());
        assertEquals(1, model.omittedPairs());
        assertArrayEquals(new boolean[]{true, false, false, true, false}, model.mz());
        assertArrayEquals(new double[]{Double.NaN, 0}, model.y()[2]);
        assertArrayEquals(new double[]{Double.NaN, 6}, model.y()[3]);
        assertArrayEquals(new double[]{7, Double.NaN}, model.y()[4]);
        assertArrayEquals(new double[]{1, 0}, model.x()[3][0]);
        assertArrayEquals(new double[]{1, 16}, model.x()[3][1]);
    }

    @Test void ranksBeforeFilteringUsingAverageTiesAndUntransformedCovariates() throws IOException {
        var data = read(ALL, null, List.of("fat", "age"), true, 0);
        var complete = data.sample("fat", AGE, false);
        var fiml = data.sample("fat", AGE, true);
        assertEquals(7, complete.rankedObservations());
        assertEquals(8, data.sample("age", List.of(), true).rankedObservations());
        // The singleton with value 0 ranks first. The two 2s have rank 3.5 of 7.
        assertEquals(-.6744897501960817, complete.y()[0][0], 1e-12);
        assertEquals(3.5 / 8, new NormalDistribution().cumulativeProbability(complete.y()[0][1]), 1e-12);
        assertEquals(complete.y()[0][1], complete.y()[1][0]);
        assertArrayEquals(complete.y()[0], fiml.y()[0]);
        assertArrayEquals(new double[]{1, 11}, complete.x()[0][0]);
        assertEquals(1.150349380376008, fiml.y()[3][1], 1e-12);
    }

    @Test void derivesFromOriginalValuesAndPropagatesMissingInputs() throws IOException {
        String specs = DERIVED + "total\tsum\tfat, age,cell\nratio\tratio\tfat,age\n";
        var raw = read(ALL, specs, List.of("total", "ratio"), false, 0);
        assertArrayEquals(new double[]{12.1, 14.2}, raw.sample("total", List.of(), false).y()[0]);
        var ratio = raw.sample("ratio", List.of(), true);
        assertArrayEquals(new double[]{1.0 / 11, 2.0 / 12}, ratio.y()[0]);
        assertArrayEquals(new double[]{Double.NaN, 6.0 / 16}, ratio.y()[3]);
        assertEquals(1, ratio.omittedPairs());
        var ranked = read(ALL, specs, List.of("fat", "ratio"), true, .5)
                .sample("ratio", List.of(), false);
        assertEquals(6, ranked.rankedObservations());
        assertEquals(1.5 / 6, new NormalDistribution().cumulativeProbability(ranked.y()[0][0]), 1e-12);
    }

    @Test void rejectsBadIdentifiersHeadersAndInvalidValuesEvenOnSingletons() {
        for (String row : List.of("m\t2\tMZ\t3\t10\t0", "m\t1\tDZ\t3\t10\t0",
                "\t2\tMZ\t1\t22\t.1", "NA\t2\tMZ\t1\t22\t.1", "x\t0\tMZ\t1\t22\t.1",
                "x\t2\tmz\t1\t22\t.1", "x\t2\tDZ\t1\t22", "x\t2\tDZ\tNaN\t22\t0",
                "x\t2\tDZ\t1\tInf\t0", "x\t2\tDZ\t1\t22\t1e309", "x\t2\tDZ\t.\t22\t0"))
            assertThrows(IOException.class, () -> read(COMPLETE + row + "\n", null, List.of("fat"), false, 0), row);
        for (String bad : List.of(COMPLETE.replace("pair", "id"), COMPLETE.replace("cell", "age"),
                COMPLETE.replace("fat", "fat2"), HEAD))
            assertThrows(IOException.class, () -> read(bad, null, List.of("fat"), false, 0));
    }

    @Test void rejectsInvalidRecipesAndNonpositiveDenominators() {
        for (String recipe : List.of("r\tsum\tfat", "r\tratio\tfat,age,cell", "r\tsum\tfat,",
                "r\tmean\tfat,cell", "r\tsum\tfat,absent", "fat\tsum\tage,cell",
                "r\tsum\tfat,age\nr\tratio\tfat,age", "q\tsum\tfat,age\nr\tratio\tq,cell"))
            assertThrows(IOException.class, () -> read(COMPLETE, DERIVED + recipe, List.of("r"), false, 0), recipe);
        for (String denominator : List.of("0", "-1", "-0.0"))
            assertThrows(IOException.class, () -> read(COMPLETE + "x\t1\tDZ\t1\t" + denominator + "\t0\n",
                    DERIVED + "r\tratio\tfat,age", List.of("r"), true, .375));
    }

    @Test void requiresCompletePairsInBothGroupsAndKnownModelColumns() throws IOException {
        var singleDz = read(HEAD + "m\t1\tMZ\t2\t2\t0\nm\t2\tMZ\t4\t2\t0\nd\t1\tDZ\t1\t3\t1\n",
                null, List.of("fat"), false, 0);
        for (boolean fiml : new boolean[]{true, false})
            assertThrows(IOException.class, () -> singleDz.sample("fat", AGE, fiml));
        var data = read(COMPLETE, null, List.of("fat"), false, 0);
        assertThrows(IOException.class, () -> data.sample("unknown", AGE, true));
        assertThrows(IOException.class, () -> data.sample("fat", List.of("unknown"), false));
        assertThrows(IOException.class, () -> data.sample("fat", List.of("age", "age"), false));
        assertThrows(IOException.class, () -> read(COMPLETE, null, List.of("fat"), true, 1));
    }
}
