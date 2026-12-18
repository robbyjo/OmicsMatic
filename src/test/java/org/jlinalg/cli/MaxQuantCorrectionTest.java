/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class MaxQuantCorrectionTest {
    private static final double EPS = 1e-12;

    // Different row totals yield [0.8, 0.2] and [0.1, 0.9] after normalization.
    private static MaxQuantCorrection asymmetric() {
        return new MaxQuantCorrection(new double[][]{{8,2},{10,90}});
    }

    @Test void recoversKnownMixtureWithObservedRows() {
        assertArrayEquals(new double[]{10,20},asymmetric().correct(new double[]{12,19}),EPS);
    }

    @Test void removesZeroIndicesOnBothAxesWithoutRenormalizing() {
        var model = asymmetric();
        assertArrayEquals(new double[]{10,0},model.correct(new double[]{8,0}),EPS);
        assertArrayEquals(new double[]{0,20},model.correct(new double[]{-0.0,18}),EPS);
    }

    @Test void clipsNegativeSolutionWithoutNonnegativeRefit() {
        // The exact unconstrained solution is (10.2, -0.8). NNLS would also change x[0].
        assertArrayEquals(new double[]{10.2,0},asymmetric().correct(new double[]{8,0.3}),EPS);
    }

    @Test void retainsOrderForSeparatedChannels() {
        var model = new MaxQuantCorrection(new double[][]{{6,3,1},{2,7,1},{1,1,8}});
        assertArrayEquals(new double[]{10,0,20},model.correct(new double[]{8,0,17}),EPS);
    }

    @Test void equalIntensitiesAndPivotTies() {
        var model = new MaxQuantCorrection(new double[][]{{5,4,1},{5,1,4},{0,1,1}});
        assertArrayEquals(new double[]{7,7,7},model.correct(new double[]{7,7,7}),EPS);
    }

    @Test void rowPivotingAndOneChannelInputs() {
        var swapped = new MaxQuantCorrection(new double[][]{{0,1},{1,0}});
        assertArrayEquals(new double[]{6,4},swapped.correct(new double[]{4,6}),EPS);
        var single = new MaxQuantCorrection(new double[][]{{Double.MIN_VALUE}});
        assertArrayEquals(new double[]{Double.MIN_VALUE},single.correct(new double[]{Double.MIN_VALUE}));
    }

    @Test void onlyActiveSystemMustBeInvertible() {
        var singular = new MaxQuantCorrection(new double[][]{{1,1},{1,1}});
        assertArrayEquals(new double[]{0,0},singular.correct(new double[]{0,0}));
        assertArrayEquals(new double[]{2,0},singular.correct(new double[]{1,0}),EPS);
        assertThrows(IllegalArgumentException.class,() -> singular.correct(new double[]{1,2}));
        assertArrayEquals(new double[]{4,0},singular.correct(new double[]{2,0}),EPS);
    }

    @Test void singularPrincipalSubmatrixDespiteInvertibleFullMatrix() {
        var model = new MaxQuantCorrection(new double[][]{{1,1,0},{1,1,2},{2,3,5}});
        assertThrows(IllegalArgumentException.class,() -> model.correct(new double[]{3,4,0}));
        assertArrayEquals(new double[]{1,1,1},model.correct(new double[]{1,1,1}),EPS);
        var swap = new MaxQuantCorrection(new double[][]{{0,1},{1,0}});
        assertThrows(IllegalArgumentException.class,() -> swap.correct(new double[]{0,5}));
    }

    @Test void scaleRowsWithoutOverflow() {
        var model = new MaxQuantCorrection(new double[][]{{Double.MAX_VALUE,Double.MAX_VALUE},{0,1}});
        assertArrayEquals(new double[]{8,2},model.correct(new double[]{5,2}),EPS);
        assertThrows(IllegalArgumentException.class,() -> model.correct(new double[]{Double.MAX_VALUE,0}));
    }

    @Test void doesNotMutateOrAliasInputsOrResults() {
        double[][] weights = {{8,2},{1,9}};
        double[] observed = {12,19};
        var model = new MaxQuantCorrection(weights);
        assertArrayEquals(new double[]{8,2},weights[0]);
        weights[0][0] = 0;
        double[] first = model.correct(observed);
        assertArrayEquals(new double[]{10,20},first,EPS);
        first[0] = 0;
        assertArrayEquals(new double[]{10,20},model.correct(observed),EPS);
        assertArrayEquals(new double[]{12,19},observed);
    }

    @Test void rejectsInvalidMatrixShapes() {
        for (double[][] bad : new double[][][]{null,{},{{}},{{1,2},null},{{1},{1,2}},new double[33][33]})
            assertThrows(IllegalArgumentException.class,() -> new MaxQuantCorrection(bad));
    }

    @Test void rejectsInvalidWeights() {
        for (double bad : new double[]{0,-1,Double.NaN,Double.POSITIVE_INFINITY,Double.NEGATIVE_INFINITY})
            assertThrows(IllegalArgumentException.class,() -> new MaxQuantCorrection(new double[][]{{1,0},{bad,0}}));
    }

    @Test void rejectsInvalidMeasurementsEvenWithOtherChannelsZero() {
        var model = asymmetric();
        for (double[] bad : new double[][]{null,{}, {1},{1,2,3},{0,-1},{0,Double.NaN},
                {Double.POSITIVE_INFINITY,0},{0,Double.NEGATIVE_INFINITY}})
            assertThrows(IllegalArgumentException.class,() -> model.correct(bad));
    }

    @Test void cacheEvictionAndSignBitPreserveChannelOrder() {
        double[][] identity = new double[32][32];
        for (int i = 0; i < 32; i++) identity[i][i] = 1;
        var model = new MaxQuantCorrection(identity);
        for (int mask = 0; mask < 600; mask++) {
            double[] y = new double[32];
            for (int i = 0; i < 9; i++) if ((mask & (1 << i)) != 0) y[i] = i + 1;
            y[31] = 1000 + mask;
            assertArrayEquals(y,model.correct(y));
        }
    }
}
