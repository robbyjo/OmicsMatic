/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.util.ArrayList;
import java.util.List;
import org.jlinalg.cli.RapidoModel.Input;
import org.junit.jupiter.api.Test;

class RapidoModelTest {
    private static final double EPS = 2e-14;
    private final List<String> warnings = new ArrayList<>();

    private static Input cc(String block, double beta, double se) {
        return new Input(block, beta, se, Double.NaN, Double.NaN);
    }

    @Test void noncontiguousBlocksHaveIndependentNullMass() throws IOException {
        List<Input> rows = List.of(cc("x", 2, 1), cc("y", 2, 1), cc("x", -2, 1));
        var result = RapidoModel.fit(rows, false, 1, .25, null, true, warnings);
        double mass = .25 * Math.E / Math.sqrt(2);
        double paired = mass / (1 + 2 * mass);
        assertArrayEquals(new double[] {paired, mass / (1 + mass), paired}, result.ppi(), EPS);
        assertArrayEquals(result.initialPpi(), result.ppi());
        assertNotSame(result.initialPpi(), result.ppi());
        assertArrayEquals(new int[] {0, 1, 2}, result.order());
        assertTrue(Double.isNaN(result.sdY()) && Double.isNaN(result.initialSdY()));
        assertTrue(warnings.isEmpty());
    }

    @Test void topCountUsesAbsoluteWeightsAndStableTies() throws IOException {
        var rows = List.of(cc("a", .2, .01), cc("b", -10, 1), cc("c", 10, 1));
        var result = RapidoModel.fit(rows, false, .2, .1, 2., false, warnings);
        assertTrue(result.initialPpi()[0] > result.initialPpi()[1]);
        assertTrue(Double.isNaN(result.ppi()[0]));
        assertArrayEquals(new int[] {1, 2}, result.order());
        assertEquals(result.initialPpi()[1], result.ppi()[1]);
        assertEquals(result.initialPpi()[2], result.ppi()[2]);
        assertArrayEquals(new int[] {1}, RapidoModel.fit(rows, false, .2, .1, 1., true, warnings).order());
    }

    @Test void strictFilterUsesFirstPassThenRefitsSurvivors() throws IOException {
        var rows = List.of(cc("a", 2, 1), cc("a", .1, 1), cc("a", -2, 1));
        var full = RapidoModel.fit(rows, false, 1, .25, null, false, warnings);
        double cutoff = full.ppi()[1];
        var refit = RapidoModel.fit(rows, false, 1, .25, cutoff, true, warnings);
        assertArrayEquals(new int[] {0, 2}, refit.order());
        assertArrayEquals(full.ppi(), refit.initialPpi());
        assertTrue(Double.isNaN(refit.ppi()[1]));
        assertTrue(refit.ppi()[0] > full.ppi()[0]);
        double mass = .25 * Math.E / Math.sqrt(2);
        assertEquals(mass / (1 + 2 * mass), refit.ppi()[2], EPS);
    }

    private static List<Input> quantitative() {
        return List.of(new Input("a", .1, 1, .5, 32), new Input("b", 4, .5, .5, 80));
    }

    @Test void quantitativeScaleUsesGlobalThroughOriginFit() throws IOException {
        // x = (1,4), y = (16,40), through-origin slope = 176/17.
        var result = RapidoModel.fit(quantitative(), true, .15, 1e-4, null, true, warnings);
        assertEquals(Math.sqrt(176. / 17), result.sdY(), EPS);
        assertEquals(result.sdY(), result.initialSdY());
        assertArrayEquals(new double[] {9.013634283392898e-5, .9972551445194181}, result.ppi(), EPS);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("sdY")));
    }

    @Test void quantitativeWrapperLeavesTheHelperPriorProbabilityAtDefault() throws IOException {
        var original = RapidoModel.fit(quantitative(), true, .15, 1e-4, null, false, warnings);
        var custom = RapidoModel.fit(quantitative(), true, .15, .5, null, false, warnings);
        assertArrayEquals(original.ppi(), custom.ppi());
        assertTrue(warnings.stream().anyMatch(s -> s.contains("pi_i")));
    }

    @Test void quantitativeRefitReestimatesScaleAfterFiltering() throws IOException {
        var refit = RapidoModel.fit(quantitative(), true, .15, 1e-4, .01, true, warnings);
        var fixed = RapidoModel.fit(quantitative(), true, .15, 1e-4, .01, false, warnings);
        assertArrayEquals(new int[] {1}, refit.order());
        assertEquals(Math.sqrt(10), refit.sdY(), EPS);
        assertEquals(Math.sqrt(176. / 17), refit.initialSdY(), EPS);
        assertEquals(refit.initialSdY(), fixed.sdY());
        assertTrue(Double.isNaN(refit.ppi()[0]));
        assertTrue(Double.isNaN(fixed.ppi()[0]));
        assertEquals(.996412220004063, refit.ppi()[1], EPS);
        assertEquals(refit.initialPpi()[1], fixed.ppi()[1]);
    }

    @Test void logSpaceProtectsVeryLargeBayesFactors() throws IOException {
        var rows = List.of(cc("a", 100, 1), cc("a", 0, 1), cc("a", -100, 1));
        assertArrayEquals(new double[] {.5, 0, .5},
                RapidoModel.fit(rows, false, 1, 1e-4, null, false, warnings).ppi(), EPS);
    }

    @Test void sourceRoundingIsDiagnosed() throws IOException {
        var rows = List.of(cc("a", 1e-12, 1e-12));
        assertEquals(0., RapidoModel.fit(rows, false, 1, .1, null, false, warnings).ppi()[0]);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("rounded")));
    }

    @Test void heritabilityPriorUsesEachSampleSize() throws IOException {
        var inputs = List.of(new Input("a", 0, .2, .5, 100), new Input("b", 0, .2, .8, 25));
        assertEquals(Math.sqrt(4.8), RapidoModel.prior(inputs, .6, .1), EPS);
        assertThrows(IOException.class, () -> RapidoModel.prior(inputs, 1.01, .1));
        assertThrows(IOException.class, () -> RapidoModel.prior(inputs, .6, 0));
        assertThrows(IOException.class, () -> RapidoModel.prior(List.of(), .6, .1));
        assertThrows(IOException.class, () -> RapidoModel.prior(List.of(cc("a", 2, 1)), .6, .1));
    }

    @Test void invalidRowsDoNotProduceScores() {
        for (var row : List.of(cc("", 1, .5), cc("a", Double.NaN, 1), cc("a", 1, 0), cc("a", 1, -1)))
            assertThrows(IOException.class, () -> RapidoModel.fit(List.of(row), false, 1, .2, null, true, warnings));
        for (var row : List.of(new Input("a", 1, .1, .5, 0), new Input("a", 1, .1, 1.2, 42),
                new Input("a", 1, .1, 0, 42), cc("a", 2, 1)))
            assertThrows(IOException.class, () -> RapidoModel.fit(List.of(row), true, 1, .2, null, true, warnings));
        assertThrows(IOException.class, () -> RapidoModel.fit(List.of(), false, 1, .2, null, false, warnings));
        assertThrows(IOException.class, () -> RapidoModel.fit(quantitative(), true, 0, .2, null, true, warnings));
    }

    @Test void badTopCountsAndEmptySelectionsAreRejected() {
        for (double f : new double[] {Double.NaN, -1, 1.5, 3, .999})
            assertThrows(IOException.class, () -> RapidoModel.fit(quantitative(), false, .2, .1, f, true, warnings));
        // Quantitative fits always filter on PPI, even at a value of one.
        assertThrows(IOException.class, () -> RapidoModel.fit(quantitative(), true, .15, .1, 1., true, warnings));
    }
}
