/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Map;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class PerseusDiaRanksTest {
    private static PerseusDiaRanks.Settings seeds(int primary,String other) throws IOException {
        return PerseusDiaRanks.settings(Map.of("permutations","all","imputation-seeds",other),primary);
    }

    @Test void seedOrderAndDefaultsAreExplicit() throws IOException {
        assertNull(PerseusDiaRanks.settings(Map.of(),7));
        assertArrayEquals(new int[]{7,3,-9,0},seeds(7,"3, 7, -9, 0").seeds());
        assertFalse(seeds(7,"2").adjusted());
        assertTrue(PerseusDiaRanks.settings(Map.of("rank-by","p-s0"),7).adjusted());
    }

    @Test void signedBoundariesCannotMasqueradeAsDistinctSeeds() {
        assertThrows(IOException.class,() -> seeds(Integer.MIN_VALUE,"2147483647"));
        assertThrows(IOException.class,() -> seeds(1,"-2147483647,-2147483648"));
        assertThrows(IOException.class,() -> seeds(1,"-0,0"));
        assertThrows(IOException.class,() -> seeds(8,"-8"));
    }

    private static PerseusStatistics.Test t(double difference,double p,double adjusted) {
        return new PerseusStatistics.Test(difference,1,2,0,p,0,adjusted);
    }

    @Test void signedZeroAndUnderflowShareRanks() {
        var report = new PerseusStatistics.Report(new PerseusStatistics.Test[]{
                t(-2,0,.9), t(3,0,.1), t(0,1,1), t(1,.8,.7), t(-1,.9,.5)
        },new double[5],new boolean[5],new PerseusStatistics.Threshold[0]);
        var plain = PerseusDiaRanks.rank(report,false);
        assertArrayEquals(new int[]{2,2,2,1,5},plain.ranks());
        assertArrayEquals(new Integer[]{3,0,1,2,4},plain.order());
        assertEquals(0L,Double.doubleToRawLongBits(plain.scores()[0]));
        assertArrayEquals(new int[]{5,2,3,1,4},PerseusDiaRanks.rank(report,true).ranks());
    }

    @Test void budgetCoversEveryFitAndEveryRawColumn() {
        assertDoesNotThrow(() -> PerseusDiaRanks.checkSize(10,10000,1000,10000,1000));
        assertThrows(IOException.class,() -> PerseusDiaRanks.checkSize(10,10001,1000,10001,10));
        assertThrows(IOException.class,() -> PerseusDiaRanks.checkSize(10,0,8,10001,1000));
        assertThrows(IOException.class,() -> PerseusDiaRanks.checkSize(50000,1000000,100000,1000000,10));
    }

    @Test void emptyRankingHasNoPositions() {
        var fit = new PerseusStatistics.Report(new PerseusStatistics.Test[0],new double[0],
                new boolean[0],new PerseusStatistics.Threshold[0]);
        assertEquals(0,PerseusDiaRanks.rank(fit,false).order().length);
    }
}
