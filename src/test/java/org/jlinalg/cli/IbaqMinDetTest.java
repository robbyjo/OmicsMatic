/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class IbaqMinDetTest {
    @Test void settingsIncludePrimaryOnceInNumericOrder() throws IOException {
        var standard = IbaqMinDet.settings(Map.of());
        assertFalse(standard.grid());
        assertArrayEquals(new double[]{.01}, standard.probabilities());
        var grid = IbaqMinDet.settings(Map.of("mindet-grid","1, 0, 1e-2", "mindet-q",".010"));
        assertTrue(grid.grid());
        assertArrayEquals(new double[]{0,.01,1},grid.probabilities());
        var additional = IbaqMinDet.settings(Map.of("mindet-grid","0,1", "mindet-q",".3"));
        assertArrayEquals(new double[]{0,.3,1}, additional.probabilities());
    }

    @Test void rejectOutOfRangeBeforeRounding() {
        for (String p : List.of("1.00000000000000001","-1e-444","1e-444"," ","0x1p-1","NaN"))
            assertThrows(IOException.class, () -> IbaqMinDet.settings(Map.of("mindet-q",p)));
        assertThrows(IOException.class, () -> IbaqMinDet.settings(Map.of("mindet-grid",".05,5e-2")));
    }

    @Test void quantilesUseOnlyTheSortedPrefix() {
        double x = Math.nextUp(3.0);
        double[] values = {-2,0,x,x,999};
        assertTrue(Double.isNaN(IbaqMinDet.quantile(values,0,.8)));
        assertEquals(-2,IbaqMinDet.quantile(values,1,1));
        assertEquals(-2,IbaqMinDet.quantile(values,4,0));
        assertEquals(-.5,IbaqMinDet.quantile(values,4,.25));
        assertEquals(x/2,IbaqMinDet.quantile(values,4,.5));
        assertEquals(x,IbaqMinDet.quantile(values,4,.88));
        assertEquals(x,IbaqMinDet.quantile(values,4,1));
    }

    private static final int[] A = {0,1,2}, B = {3,4,5};

    @Test void equalLogValuesDoNotAcquireVarianceWhenAveraged() {
        double x = Math.log(10)/Math.log(2);
        double[] data = {x,x,x,0,0,0};
        for (boolean welch : new boolean[]{true,false}) {
            var fit = PerseusStatistics.ibaqTwo(data,A,B,welch);
            assertEquals(x,fit.difference());
            assertEquals(0,fit.se());
            assertEquals(0,fit.statistic());
            assertEquals(1,fit.p());
            assertFalse(PerseusCli.ibaqPass(fit));
        }
    }

    @Test void singleConstantArmStillTestsUsingTheOtherVariance() {
        double x = Math.log(10)/Math.log(2);
        double[] data = {x,x,x,0,1,2};
        for (boolean welch : new boolean[]{true,false}) {
            var fit = PerseusStatistics.ibaqTwo(data,A,B,welch);
            assertEquals(x-1,fit.difference());
            assertEquals(Math.sqrt(1.0/3),fit.se(),1e-14);
            assertEquals(welch ? 2 : 4,fit.df(),1e-14);
            double[] varied = {x,2,3,0,1,2};
            assertEquals(PerseusStatistics.two(varied,A,B,welch,0),PerseusStatistics.ibaqTwo(varied,A,B,welch));
        }
    }
}
