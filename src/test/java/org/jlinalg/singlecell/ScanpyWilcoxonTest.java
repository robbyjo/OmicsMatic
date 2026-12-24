/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.singlecell.ScanpyWilcoxon.Scale.*;
import org.junit.jupiter.api.Test;

class ScanpyWilcoxonTest {
    @Test void signedValuesSurroundAnImplicitZeroBlock() {
        var s = new ScanpyWilcoxon(new int[]{3,3}, new int[]{1,0}, -1, true, AS_IS, Math.E);
        var r = s.rank(new double[]{4,-1,0,-2,4}, new int[]{1,0,1,0,1});
        double variance = (1.0 - 12.0/210) * 3 * 3 * 7 / 12;
        assertEquals((3.5+5.5+5.5-10.5)/Math.sqrt(variance), r[0].score(), 1e-14);
        assertEquals(-r[0].score(), r[1].score());
        assertEquals(r[0].p(), r[1].p());
        assertTrue(Double.isNaN(r[0].log2FoldChange()));
        assertEquals(2.0/3, r[0].referenceFraction());
    }

    @Test void contrastSpecificTiesAndVariance() {
        var s = new ScanpyWilcoxon(new int[]{2,2,2}, new int[]{0,1}, 2, true, LOG_MEAN, Math.E);
        var r = s.rank(new double[]{2,2}, new int[]{1,1});
        assertTrue(r[0].constant());
        assertEquals(0, r[0].score());
        assertEquals(1, r[0].p());
        assertEquals(Math.sqrt(3), r[1].score(), 1e-14);
        assertEquals(0, r[1].referenceFraction());
    }

    @Test void logBaseAndAveragingConventions() {
        var v = new double[]{1,3,1,1};
        var g = new int[]{0,0,1,1};
        var a = new ScanpyWilcoxon(new int[]{2,2}, new int[]{0}, -1, false, LOG_MEAN, 2).rank(v,g)[0];
        var b = new ScanpyWilcoxon(new int[]{2,2}, new int[]{0}, -1, false, LINEAR_MEAN, 2).rank(v,g)[0];
        assertEquals(a.score(), b.score());
        assertEquals(Math.log((3+1e-9)/(1+1e-9))/Math.log(2), a.log2FoldChange(), 1e-14);
        assertEquals(Math.log((4+1e-9)/(1+1e-9))/Math.log(2), b.log2FoldChange(), 1e-14);
    }

    @Test void largeSparseCellCountsDoNotOverflowRankOrVariance() {
        var s = new ScanpyWilcoxon(new int[]{120000,80000}, new int[]{0,1}, -1, true, LOG_MEAN, Math.E);
        var r = s.rank(new double[]{1}, new int[]{1});
        assertEquals(Math.sqrt(1.5), r[1].score(), 1e-10);
        assertEquals(-r[1].score(), r[0].score());
        assertEquals(1.0/80000, r[1].fraction());
        assertTrue(s.rank(new double[0], new int[0])[1].constant());
    }

    @Test void smallTailUsesSurvivalFunction() {
        var s = new ScanpyWilcoxon(new int[]{100,100}, new int[]{0}, -1, true, LOG_MEAN, Math.E);
        double[] a = new double[100];
        java.util.Arrays.fill(a, 2);
        var r = s.rank(a, new int[100])[0];
        assertEquals(Math.sqrt(199), r.score(), 1e-12);
        assertTrue(r.p() > 0 && r.p() < 1e-40);
    }

    @Test void correctionsPreserveOriginalIndicesAndTies() {
        double[] p = {.2,.005,1,.005,0};
        assertArrayEquals(new double[]{.25, .025/3, 1, .025/3, 0}, ScanpyWilcoxon.adjust(p,false),1e-15);
        assertArrayEquals(new double[]{1,.025,1,.025,0}, ScanpyWilcoxon.adjust(p,true),1e-15);
        assertThrows(IllegalArgumentException.class, () -> ScanpyWilcoxon.adjust(new double[]{Double.NaN},false));
    }

    @Test void rejectInvalidSamplesAndLogInput() {
        assertThrows(IllegalArgumentException.class, () ->
                new ScanpyWilcoxon(new int[]{2,0}, new int[]{0}, -1, false, LOG_MEAN, 2));
        assertThrows(IllegalArgumentException.class, () ->
                new ScanpyWilcoxon(new int[]{2,2}, new int[]{0}, 0, true, LOG_MEAN, 2));
        var s = new ScanpyWilcoxon(new int[]{2,2}, new int[]{0}, -1, true, LOG_MEAN, 2);
        for (double x : new double[]{-1, Double.NaN, Double.POSITIVE_INFINITY, 3000})
            assertThrows(IllegalArgumentException.class, () -> s.rank(new double[]{x},new int[]{1}));
        assertThrows(IllegalArgumentException.class, () -> s.rank(new double[3],new int[3]));
    }
}
