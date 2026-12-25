/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.coloc;

import static org.junit.jupiter.api.Assertions.*;

import java.util.List;
import org.junit.jupiter.api.Test;

final class ColocSusiePairsTest {
    private static final List<String> AB = List.of("a", "b");
    private static final ColocOptions DEFAULTS = ColocOptions.defaults();

    private static ColocSusieInput single(List<String> ids, double... logBf) {
        return new ColocSusieInput(ids, logBf, new int[]{0});
    }

    @Test void hypothesesEnumerateSharedAndDistinctCausesInMatchedOrder() {
        var first = single(AB, Math.log(2), Math.log(3));
        var second = single(List.of("b", "a"), Math.log(5), Math.log(7));
        var priors = new ColocOptions(.1, .05, .02, 1, true, null, null);
        var result = ColocSusiePairs.analyze(first, second, priors);
        assertEquals(AB, result.variants());
        assertEquals(0, result.trimmed());
        assertEquals(1, result.pairs().size());
        var pair = result.pairs().get(0);
        assertEquals(0, pair.firstEffect());
        assertEquals(0, pair.secondEffect());
        assertEquals(1.0, pair.firstOverlap());
        assertEquals(1.0, pair.secondOverlap());
        // H3 uses 2*5 + 3*7 = 31. H4 uses 2*7 + 3*5 = 29.
        // Multiplying the five unnormalized hypothesis masses by 200 gives integers.
        assertArrayEquals(new double[]{200./567, 100./567, 120./567, 31./567, 116./567},
                pair.hypotheses(), 1e-14);
        assertArrayEquals(new double[]{14./29, 15./29}, pair.conditional(), 1e-14);
    }

    @Test void matchesOriginalDominantSharedCancellationEvenWhenDistinctSupportExists() {
        // Frozen coloc 6.0.3 control in susie-original603-audit.zip, dominant-shared.
        var trait = single(AB, 1000, 950);
        var pair = ColocSusiePairs.analyze(trait, trait, DEFAULTS).pairs().get(0);
        assertArrayEquals(new double[]{0, 0, 0, 0, 1}, pair.hypotheses(), 0.0);
        assertEquals(1.0, pair.conditional()[0]);
        assertEquals(3.7200759760208361e-44, pair.conditional()[1], 1e-56);
        // The older stable method enumerates configurations instead of subtracting log sums.
        var stable = ColocSusie.analyze(trait, trait, DEFAULTS);
        assertTrue(stable.signalPairs().get(0).hypothesisPosteriors()[3] > 0);
    }

    @Test void sourceEffectIdsFollowInputRowOrderWithFirstTraitVaryingFastest() {
        var first = new ColocSusieInput(List.of("c", "a", "b"),
                new double[]{1, 2, 3, 0, 4, -1}, new int[]{6, 0});
        var second = new ColocSusieInput(List.of("a", "b", "c"),
                new double[]{-2, -3, -1, -4, 1, 0}, new int[]{3, 1});
        var result = ColocSusiePairs.analyze(first, second,
                new ColocOptions(1e-4, 1e-4, 5e-6, 1, true, null, null));
        assertEquals(List.of("c", "a", "b"), result.variants());
        assertEquals(0, result.trimmed());
        assertEquals(List.of("6/3", "0/3", "6/1", "0/1"), result.pairs().stream()
                .map(p -> p.firstEffect() + "/" + p.secondEffect()).toList());
        // Both diagonal pairings have exactly cancelling log BFs at every matched SNP.
        for (int i : new int[]{0, 3}) {
            assertArrayEquals(new double[]{1./3, 1./3, 1./3},
                    result.pairs().get(i).conditional(), 1e-14);
        }
    }

    @Test void posteriorCoverageUsesAllVariantsBeforeRestrictionAndCountsEachDroppedPairOnce() {
        // Frozen coloc 6.0.3 overlap-partial-drop control. Effect IDs here are zero-based.
        var first = new ColocSusieInput(List.of("a", "b", "c"),
                new double[][]{{8, 0, 0}, {0, 8, 0}});
        var second = new ColocSusieInput(List.of("b", "c", "d"),
                new double[][]{{0, 0, 8}, {8, 0, 0}});
        var result = ColocSusiePairs.analyze(first, second, DEFAULTS);
        assertEquals(List.of("b", "c"), result.variants());
        assertEquals(3, result.trimmed());
        assertEquals(1, result.pairs().size());
        var pair = result.pairs().get(0);
        assertEquals(1, pair.firstEffect());
        assertEquals(1, pair.secondEffect());
        double represented = (Math.exp(8) + 1) / (Math.exp(8) + 2);
        assertEquals(represented, pair.firstOverlap(), 1e-14);
        assertEquals(represented, pair.secondOverlap(), 1e-14);
        assertArrayEquals(new double[]{.021726373832593363, .0064787133979556282,
                .0064787133979556282, 1.2953081521145507e-6, .9653149040633433},
                pair.hypotheses(), 1e-13);
        assertArrayEquals(new double[]{.99999988746483759, 1.1253516205509495e-7},
                pair.conditional(), 1e-14);

        var untrimmed = ColocSusiePairs.analyze(first, second,
                new ColocOptions(1e-4, 1e-4, 5e-6, .5, false, null, null));
        assertEquals(4, untrimmed.pairs().size());
        assertEquals(0, untrimmed.trimmed());
        var mixed = untrimmed.pairs().get(1);
        assertEquals(represented, mixed.firstOverlap(), 1e-14);
        assertEquals(2 / (Math.exp(8) + 2), mixed.secondOverlap(), 1e-14);
        assertArrayEquals(pair.hypotheses(), untrimmed.pairs().get(3).hypotheses(), 1e-14);
    }

    @Test void distinguishNoEligiblePairFromNoCredibleEffects() {
        var first = single(List.of("a", "b", "c"), 0, 0, 10);
        var second = single(AB, 1, 0);
        var excluded = ColocSusiePairs.analyze(first, second, DEFAULTS);
        assertTrue(excluded.pairs().isEmpty());
        assertEquals(1, excluded.trimmed());
        var empty = new ColocSusieInput(AB, new double[0][]);
        for (var result : List.of(ColocSusiePairs.analyze(empty, second, DEFAULTS),
                ColocSusiePairs.analyze(first, empty, DEFAULTS))) {
            assertTrue(result.pairs().isEmpty());
            assertEquals(0, result.trimmed());
        }
    }

    @Test void requiresAtLeastTwoSharedVariantsAndFiniteBfAcrossTheFullSignal() {
        var first = single(AB, 2, 0);
        for (var other : List.of(single(List.of("b", "c"), 1, 1),
                single(List.of("c", "d"), 1, 1),
                single(AB, 0, Double.NEGATIVE_INFINITY),
                single(List.of("a", "b", "c"), 1, 2, Double.NEGATIVE_INFINITY))) {
            assertThrows(IllegalArgumentException.class, () -> ColocSusiePairs.analyze(first, other, DEFAULTS));
            assertThrows(IllegalArgumentException.class, () -> ColocSusiePairs.analyze(other, first, DEFAULTS));
        }
    }

    @Test void refusesWeightsEvenWhenTheyWouldBeUniform() {
        var trait = single(AB, 3, 2);
        double[] w = {1, 1};
        for (var options : List.of(new ColocOptions(.1, .1, .01, .5, true, w, null),
                new ColocOptions(.1, .1, .01, .5, true, null, w))) {
            assertThrows(IllegalArgumentException.class, () -> ColocSusiePairs.analyze(trait, trait, options));
        }
    }

    @Test void marginalPriorLimitsApplyBeforeIntersectingVariantPopulations() {
        var large = single(List.of("a", "b", "c", "d"), 5, 3, 1, 0);
        var small = single(AB, 5, 3);
        for (double p : new double[]{.25, .3}) {
            var first = new ColocOptions(p, .1, .01, .5, true, null, null);
            var second = new ColocOptions(.1, p, .01, .5, true, null, null);
            assertThrows(IllegalArgumentException.class, () -> ColocSusiePairs.analyze(large, small, first));
            assertThrows(IllegalArgumentException.class, () -> ColocSusiePairs.analyze(small, large, second));
        }
        var shared = new ColocOptions(.1, .1, .5, .5, true, null, null);
        assertThrows(IllegalArgumentException.class, () -> ColocSusiePairs.analyze(small, small, shared));
    }
}
