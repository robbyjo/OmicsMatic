/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.util.List;
import org.junit.jupiter.api.Test;

class GgdistStatsTest {
    private static final double EPS = 1e-14;

    @Test void medianAndCentralQuantilesRespectPlottingScaleAndWidthOrder() {
        var intervals = GgdistStats.intervals(new double[]{6, 0, 2, 4}, new double[]{.95, .66, 1, 0});
        assertEquals(List.of(.95, .66, 1.0, 0.0), intervals.stream().map(GgdistStats.Interval::width).toList());
        assertEquals(3, intervals.get(0).point());
        assertEquals(.15, intervals.get(0).lower(), EPS);
        assertEquals(5.85, intervals.get(0).upper(), EPS);
        assertEquals(1.02, intervals.get(1).lower(), EPS);
        assertEquals(4.98, intervals.get(1).upper(), EPS);
        assertEquals(6, intervals.get(2).upper());
        assertEquals(3, intervals.get(3).lower());
    }

    @Test void scottUsesPopulationVarianceAndIncludesBothEndpoints() {
        // With n=4 and this spread Scott's population-SD width yields two bins;
        // switching to sample SD would incorrectly return a single bin.
        var result = GgdistStats.calculate(new double[]{0, 0, 0, 1}, new double[]{.66}, null);
        assertEquals(2, result.bins().size());
        assertEquals(new GgdistStats.Bin(0, .5, 3, 1.5), result.bins().get(0));
        assertEquals(new GgdistStats.Bin(.5, 1, 1, .5), result.bins().get(1));
        assertEquals(12, result.slab().size());
    }

    @Test void fixedBoundarySlabsKeepEmptyBinsAndObservedMidpointCdf() {
        var result = GgdistStats.calculate(new double[]{.2,1,1,1.5,2,3.7}, new double[]{.95}, 1.0);
        assertEquals(List.of(3,2,0,1), result.bins().stream().map(GgdistStats.Bin::count).toList());
        var slab = result.slab();
        assertEquals(24, slab.size());
        assertEquals(new GgdistStats.Slab(0, .5, 0), slab.get(0));
        assertEquals(2 * Math.ulp(1.0), slab.get(1).x());
        assertEquals(new GgdistStats.Slab(.5, .5, 0), slab.get(2));
        assertEquals(new GgdistStats.Slab(.5, .5, 1.0/6), slab.get(3));
        assertEquals(new GgdistStats.Slab(1, .5, .5), slab.get(5));
        assertEquals(0, slab.get(12).pdf());
        assertEquals(1, slab.get(23).cdf());
    }

    @Test void fixedWidthsForSingletonAndConstantGroupFollowOriginalBreakSelection() {
        var singleton = GgdistStats.calculate(new double[]{10}, new double[]{.66}, 50.0);
        assertEquals(List.of(new GgdistStats.Bin(0,50,1,.02)), singleton.bins());
        var constant = GgdistStats.calculate(new double[]{10,10}, new double[]{.95}, 50.0);
        assertEquals(List.of(new GgdistStats.Bin(9,10,2,1)), constant.bins());
        var scott = GgdistStats.calculate(new double[]{10,10}, new double[]{.66}, null);
        assertEquals(List.of(new GgdistStats.Bin(9.5,10.5,2,1)), scott.bins());
    }

    @Test void invalidSamplesAndWidthsReportActionableErrors() {
        assertThrows(IllegalArgumentException.class, () -> GgdistStats.calculate(new double[0], new double[]{.66}, null));
        assertThrows(IllegalArgumentException.class, () -> GgdistStats.intervals(new double[]{Double.NaN}, new double[]{.95}));
        assertThrows(IllegalArgumentException.class, () -> GgdistStats.intervals(new double[]{1}, new double[]{1.1}));
        assertThrows(IllegalArgumentException.class, () -> GgdistStats.calculate(new double[]{1}, new double[]{.66}, 0.0));
    }
}
