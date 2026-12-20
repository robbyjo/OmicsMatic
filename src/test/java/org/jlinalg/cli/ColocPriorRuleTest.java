/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

final class ColocPriorRuleTest {
    private static final double[] SHARED = {0.01, 0.02, 0.01, 0.05, 0.91};
    private static final double[] DISTINCT = {0.01, 0.02, 0.01, 0.91, 0.05};
    private static final double[] NEITHER = {1, 0, 0, 0, 0};

    @ParameterizedTest
    @ValueSource(strings = {"H4 > 0.5", "H4 > 0.9 & H4/H3 > 3", "H4 > 3*H3 & H0 < 0.1",
            " H4/(H3+H4) >= .9 ", "H4 > 9E-1 & H0 <= 1e-02", "H4-H3*2 > +.8",
            "(H4 > H3) & (H1==H2 | H1 != H0)", "-(H4 - H3) < -0.8",
            "H4 != .05 & H3 == .05 & H2 <= H1 & H0 >= 1.e-2"})
    void reusableRulesFollowThePosterior(String text) {
        var rule = ColocPriorRule.parse(text);
        assertTrue(rule.test(SHARED));
        assertFalse(rule.test(DISTINCT));
        assertTrue(rule.test(SHARED));
    }

    @Test void arithmeticBindsBeforeComparisonAndAndBeforeOr() {
        assertTrue(ColocPriorRule.parse("H4 > .5 | H3 > .5 & H1 > .5").test(SHARED));
        assertFalse(ColocPriorRule.parse("(H4 > .5 | H3 > .5) & H1 > .5").test(SHARED));
        assertTrue(ColocPriorRule.parse("H4 > 1 - .2 - .1 & H4 > 1 / 2 / 2").test(SHARED));
        assertTrue(ColocPriorRule.parse("H4 / H3 * 2 > 30").test(SHARED));
    }

    @Test void boundaryComparisonIsExact() {
        var h = new double[]{0, 0, 0, 0.25, 0.75};
        assertTrue(ColocPriorRule.parse("H4 >= .75 & H4/H3 == 3").test(h));
        assertFalse(ColocPriorRule.parse("H4 > .75 | H4/H3 != 3").test(h));
        assertFalse(ColocPriorRule.parse("H4 < .75 | H4/H3 > 3").test(h));
        assertTrue(ColocPriorRule.parse("H4 <= .75 & H4/H3 <= 3").test(h));
    }

    @Test void infiniteRatioRemainsComparable() {
        assertTrue(ColocPriorRule.parse("H4/H3 > 3").test(new double[]{0, 0, 0, 0, 1}));
        assertTrue(ColocPriorRule.parse("-H4/H3 < -3").test(new double[]{0, 0, 0, 0, 1}));
    }

    @ParameterizedTest
    @ValueSource(strings = {"H4/H3 > 3", "H4/H3 != 0", "H0 > .5 & H4/H3 < 3", "H0 < .5 | H4/H3 == 1"})
    void indeterminateRatiosCannotSilentlyDecide(String text) {
        var rule = ColocPriorRule.parse(text);
        var error = assertThrows(IllegalArgumentException.class, () -> rule.test(NEITHER));
        assertTrue(error.getMessage().contains("0/0"));
    }

    @Test void definiteResultsWithAnIndeterminateSubexpressionFollowR() {
        assertFalse(ColocPriorRule.parse("H3 > 0 & H4/H3 > 3").test(NEITHER));
        assertFalse(ColocPriorRule.parse("H4/H3 > 3 & H3 > 0").test(NEITHER));
        assertTrue(ColocPriorRule.parse("H0 == 1 | H4/H3 == 0").test(NEITHER));
        assertTrue(ColocPriorRule.parse("H4/H3 == 0 | H0 == 1").test(NEITHER));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "  ", "H4", "H4 - H3", "1 == 1", "H4 > ", "H4 > 1e309", "H4 >= NaN",
            "H4 > Inf", "H4 > 1e-500", "H4 > .", "H4 > .5e", "H4 > 0x1", "H4 > 0.5d", "H5 > 0", "H40 == 0",
            "h4 > 0", "PP.H4.abf > 0", "H4 > .5 > .1", "H3 > .5 & H4", "H4 > (H1 > 0)",
            "H4 > 0 && H3 < .1", "H4 > 0 || H3 < .1", "H4 > 0 &", "H4 > 1)", "(H4 > 0",
            "H4 > (1 + )", "H4 > .5; H4 > 0", "H4 > 0\nH4 > .1", "H4 > .1 # ignored",
            "H4 <- 1", "H4 = .1", "H4 < system('test')", "abs(H4)>0", "H4[1] > 0", "H4^2 > 0"})
    void invalidRulesAreRejectedAtParseTime(String text) {
        assertThrows(IllegalArgumentException.class, () -> ColocPriorRule.parse(text));
    }

    @Test void syntaxAndEvaluationDepthAreBounded() {
        assertThrows(IllegalArgumentException.class, () -> ColocPriorRule.parse(null));
        assertThrows(IllegalArgumentException.class, () -> ColocPriorRule.parse(" ".repeat(1024) + "H4 > 0"));
        assertThrows(IllegalArgumentException.class, () -> ColocPriorRule.parse("-".repeat(33) + "H4 > 0"));
        assertThrows(IllegalArgumentException.class, () ->
                ColocPriorRule.parse("(".repeat(33) + "H4 > 0" + ")".repeat(33)));
        assertThrows(IllegalArgumentException.class, () -> ColocPriorRule.parse("H4+".repeat(70) + "0 > 0"));
        assertTrue(ColocPriorRule.parse("(".repeat(32) + "H4 > 0" + ")".repeat(32)).test(SHARED));
    }

    @Test void mustSupplyAllFiveFinitePosteriors() {
        var rule = ColocPriorRule.parse("H4 > 0");
        assertThrows(IllegalArgumentException.class, () -> rule.test(null));
        assertThrows(IllegalArgumentException.class, () -> rule.test(new double[4]));
        assertThrows(IllegalArgumentException.class, () -> rule.test(new double[6]));
        assertThrows(IllegalArgumentException.class, () -> rule.test(new double[]{Double.NaN, 0, 0, 0, 1}));
        assertThrows(IllegalArgumentException.class, () -> rule.test(new double[]{0, 0, 0, 0, Double.POSITIVE_INFINITY}));
    }
}
