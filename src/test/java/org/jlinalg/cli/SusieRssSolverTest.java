/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.util.ArrayList;
import java.util.List;
import org.jlinalg.cli.SusieRssSolver.Effect;
import org.jlinalg.cli.SusieRssSolver.Settings;
import org.junit.jupiter.api.Test;

final class SusieRssSolverTest {
    private static Effect effect(double v, double... alpha) {
        var effect = new Effect(alpha.length, v);
        System.arraycopy(alpha, 0, effect.alpha, 0, alpha.length);
        return effect;
    }

    @Test void preserveReportedCoverageAndMemberMassWhenEarlierSetFailsPurity() {
        var warnings = new ArrayList<String>();
        var sets = SusieRssSolver.sets(new Effect[]{effect(.1, .5, .4, .1), effect(.2, .03, .01, .96)},
                new double[][]{{1, 0, 0}, {0, 1, .3}, {0, .3, 1}}, .85, .5, warnings);
        assertEquals(1, sets.size());
        assertEquals(1, sets.get(0).index());
        assertEquals(.9, sets.get(0).coverage(), 1e-14);
        assertEquals(.96, sets.get(0).mass(), 1e-14);
        assertArrayEquals(new int[]{2}, sets.get(0).members());
        assertTrue(warnings.stream().anyMatch(s -> s.contains("member_mass")));
    }

    @Test void maskedEffectsAreIncludedInDuplicateDetection() {
        var sets = SusieRssSolver.sets(new Effect[]{effect(1e-9, .98, .02), effect(.2, .99, .01)},
                new double[][]{{1, .8}, {.8, 1}}, .95, 0, new ArrayList<>());
        assertTrue(sets.isEmpty());
    }

    @Test void purityOrderingUsesAbsoluteCorrelationsThenEffectOrder() {
        double[][] ld = {{1, -.7, .6}, {-.7, 1, -.8}, {.6, -.8, 1}};
        var sets = SusieRssSolver.sets(new Effect[]{effect(.2, .4, .3, .3), effect(.2, 0, .5, .5),
                effect(.2, .5, .5, 0), effect(.2, 1, 0, 0)}, ld, .95, .6, new ArrayList<>());
        assertEquals(List.of(3, 1, 2, 0), sets.stream().map(SusieRssSolver.Region::index).toList());
        var last = sets.get(3);
        assertEquals(.6, last.minimum());
        assertEquals(.7, last.median());
        assertEquals(.7, last.mean(), 1e-15);
    }

    @Test void tiedAlphaUsesOriginalOrderAndExactCoverageStops() {
        var sets = SusieRssSolver.sets(new Effect[]{effect(.01, .5, .5)},
                new double[][]{{1, 1}, {1, 1}}, .5, .99, new ArrayList<>());
        assertArrayEquals(new int[]{0}, sets.get(0).members());
    }

    @Test void singlePredictorPosteriorAndLogEvidenceAtEqualScores() {
        var data = new SusieRssInput(List.of("a", "b"), new double[]{5, -5},
                new double[][]{{1, -.8}, {-.8, 1}}, new boolean[2]);
        Settings cfg = new Settings(251, 1, .01, true, .001, 10, .95, 0);
        var fit = SusieRssSolver.solve(data, cfg, new ArrayList<>());
        double z2 = 25.0 * 250 / (25 + 249);
        double expected = (z2 - 1) / 250;
        assertEquals(expected, fit.effects()[0].variance, 1e-7);
        assertEquals(0.5 * (z2 - 1 - Math.log(z2)) + Math.log1p(2 * Math.sqrt(Math.ulp(1.0))),
                fit.effects()[0].evidence, 1e-10);
        assertArrayEquals(new double[]{.5, .5}, fit.pip(), 1e-13);
        assertEquals(-fit.mean()[0], fit.mean()[1], 1e-13);
    }

    @Test void zeroWeightsHaveAnExplicitFloorAndDoNotExcludeVariants() {
        var warnings = new ArrayList<String>();
        var data = new SusieRssInput(List.of("a", "b"), new double[]{15, 0},
                new double[][]{{1, 0}, {0, 1}}, new boolean[2], new double[]{0, 1});
        var fit = SusieRssSolver.solve(data, new Settings(1000, 1, .2, false, .001, 5, .95, .5), warnings);
        assertTrue(fit.pip()[0] > .99);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("zero prior")));
    }

    @Test void overflowAndInvalidVarianceChecksAreErrors() {
        var cfg = new Settings(100, 1, .1, false, .001, 10, .95, 0);
        for (double z : new double[]{Double.MAX_VALUE, Double.POSITIVE_INFINITY, 0}) {
            var data = new SusieRssInput(List.of("a", "b"), new double[]{z, 0},
                    new double[][]{{1, 0}, {0, 1}}, new boolean[2]);
            assertThrows(IllegalArgumentException.class, () -> SusieRssSolver.solve(data, cfg, new ArrayList<>()));
        }
    }
}
