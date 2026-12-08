/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class Readv2SubtypeTest {
    @Test void firstMatchingDegreeWinsAtSharedBoundaries() {
        assertEquals("Third Degree", call(0.90625, 3000).relationship());
        assertEquals("Unrelated/Consistent with Third Degree", call(0.953125, 2999.999).relationship());
        assertEquals("Second Degree", call(0.8125, 10000).relationship());
        assertEquals("First Degree", call(0.625, 10000).relationship());
        assertEquals("IdenticalTwins/SameIndividual", call(Math.nextDown(0.625), 10000).relationship());
        assertEquals("Unrelated", call(Math.nextUp(0.953125), 10000).relationship());
        assertEquals("Second Degree", Readv2Subtype.classifySummary(0.82, 0.01, 10000, 0.35, false).relationship());
        assertEquals("First Degree", Readv2Subtype.classifySummary(0.82, 0.01, 10000, 0.35, true).relationship());
    }

    @Test void originalPlotUsesThreeUnnormalizedThresholds() {
        assertArrayEquals(new double[]{0.2265625, 0.203125, 0.15625}, Readv2Subtype.plotThresholds(0.25, false));
        double[] updated = Readv2Subtype.plotThresholds(1, true);
        assertEquals("Third Degree", Readv2Subtype.classifySummary(updated[0], 0.01, 10000, 0.35, true).relationship());
    }

    @Test void subtypeUsesStrictWindowTailsAndExactInclusiveCutoffs() {
        double[] raw = {0.625 / 4, 0.90625 / 4, 0.6 / 4, 0.95 / 4};
        var result = Readv2Subtype.classify(0.75, 0.01, 40000L, 0.25, raw, false);
        assertEquals(0.5, result.outside());
        assertEquals(10000, result.effective());
        assertEquals("Siblings", result.subtype());
        assertEquals("Parent-offspring", subtype(0.3, 10000));
        assertEquals("N/A", subtype(Math.nextUp(0.3), 10000));
        assertEquals("Siblings", subtype(0.35, 10000));
        assertEquals("Siblings", subtype(Math.nextDown(0.6), 10000));
        assertEquals("NotApplicable", subtype(0.6, 10000));
        assertEquals("N/A", subtype(0.35, Math.nextDown(10000d)));
        assertEquals("N/A", Readv2Subtype.classifySummary(1.0, 0.01, 10000, 0.35, false).subtype());
    }

    @Test void mixedZColumnsAndConfidenceIntervalPreserveOriginalSemantics() {
        var first=Readv2Subtype.classifySummary(0.75, 0.01, 10000, 0.35, false);
        assertEquals(0.25, first.kinship());
        assertEquals("0.7304,0.7696", first.interval());
        assertEquals("6.25", first.zUp());
        assertEquals("12.5", first.zDown());
        var onBoundary=Readv2Subtype.classifySummary(0.625, 0, 10000, 0.35, false);
        assertEquals("inf", onBoundary.zUp());
        assertEquals("nan", onBoundary.zDown());
        var twins=Readv2Subtype.classifySummary(0.2, 0, 10000, 0.35, false);
        assertEquals("NA", twins.zDown());
        var unrelated=Readv2Subtype.classifySummary(1.0, 0.1, 10000, 0.35, false);
        assertEquals("NA", unrelated.zUp());
        assertEquals(0.9375, Double.parseDouble(unrelated.zDown()));
    }

    private static Readv2Subtype.Call call(double p0, double effective) {
        return Readv2Subtype.classifySummary(p0, 0.01, effective, 0.35, false);
    }

    private static String subtype(double outside, double effective) {
        return Readv2Subtype.classifySummary(0.75, 0.01, effective, outside, false).subtype();
    }
}
