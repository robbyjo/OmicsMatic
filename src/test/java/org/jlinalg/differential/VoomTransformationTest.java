/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.differential;

import java.util.Arrays;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class VoomTransformationTest {
    private static final double[] DEPTHS = {200, 130, 240, 100, 160, 300};
    private static final double[][] DESIGN = {{1, 0}, {1, 0}, {1, 0}, {1, 1}, {1, 1}, {1, 1}};
    private static final double[][] COUNTS = {
        {0,0,0,0,0,0}, {1,3,1,4,5,3}, {4,5,8,1,3,6}, {6,8,3,15,2,8},
        {11,7,13,3,6,7}, {3,1,6,16,20,13}, {1,3,1,4,5,3}, {4,9,0,8,3,13}};

    @Test void spanDependsOnAllRowsIncludingZeros() {
        assertEquals(1, VoomTransformation.adaptiveSpan(50), 1e-15);
        assertEquals(.65, VoomTransformation.adaptiveSpan(400), 1e-15);
        assertThrows(IllegalArgumentException.class, () -> VoomTransformation.adaptiveSpan(1));
    }

    @Test void tiedCountsHaveIdenticalWeightsAndAllZeroRowsStillGetValues() {
        var model = new VoomTransformation(COUNTS, DESIGN, DEPTHS, .85);
        assertEquals(7, model.trendFeatures().length);
        assertTrue(Arrays.stream(model.trendFeatures()).noneMatch(i -> i == 0));
        boolean[] all = {true, true};
        var row = model.transform(COUNTS[0], all);
        assertTrue(Arrays.stream(row.weights()).allMatch(w -> Double.isFinite(w) && w > 0));
        assertArrayEquals(row.logCpm(), row.adjusted(), 1e-12);
        assertArrayEquals(model.transform(COUNTS[1],all).weights(),model.transform(COUNTS[6],all).weights());
    }

    @Test void predictorScaleCannotChangePredictionOrResiduals() {
        double[][] scaled = {{1,0},{1,0},{1,0},{1,1e9},{1,1e9},{1,1e9}};
        var a = new VoomTransformation(COUNTS, DESIGN, DEPTHS, .9);
        var b = new VoomTransformation(COUNTS, scaled, DEPTHS, .9);
        for (var counts : COUNTS) {
            boolean[] intercept = {true, false};
            var expected = a.transform(counts, intercept);
            var actual = b.transform(counts, intercept);
            assertEquals(expected.coefficients()[1],actual.coefficients()[1]*1e9,1e-9);
            assertArrayEquals(expected.adjusted(),actual.adjusted(),1e-9);
        }
    }

    @Test void saturatedDesignHasUnitWeights() {
        double[][] saturated = new double[6][6];
        for (int i = 0; i < 6; i++) saturated[i][i] = 1;
        var model = new VoomTransformation(COUNTS,saturated,DEPTHS,1);
        assertEquals(0,model.residualDf());
        assertEquals(0,model.trendFeatures().length);
        var row = model.transform(COUNTS[3],new boolean[6]);
        assertArrayEquals(new double[]{1,1,1,1,1,1},row.weights());
        assertArrayEquals(new double[6],row.residuals(),1e-12);
    }

    @Test void roundoffAloneCannotIdentifyPrecision() {
        var e = assertThrows(IllegalArgumentException.class, () -> new VoomTransformation(
                new double[][]{{1,1,1,1,1,1},{2,2,2,4,4,4},{7,7,7,3,3,3}},
                DESIGN, new double[]{100,100,100,100,100,100}, 1));
        assertTrue(e.getMessage().contains("residual variation"));
    }

    @Test void degenerateInputCannotBecomeAnUnweightedReplacement() {
        assertThrows(IllegalArgumentException.class, () ->
                new VoomTransformation(new double[][]{COUNTS[0],COUNTS[1]},DESIGN,DEPTHS,1));
        assertThrows(IllegalArgumentException.class, () ->
                new VoomTransformation(new double[][]{COUNTS[1],COUNTS[1]},DESIGN,DEPTHS,1));
        assertThrows(IllegalArgumentException.class, () ->
                new VoomTransformation(COUNTS,DESIGN,new double[6],.5));
    }
}
