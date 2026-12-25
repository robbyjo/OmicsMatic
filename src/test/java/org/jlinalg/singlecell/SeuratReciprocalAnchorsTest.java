/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import org.jlinalg.singlecell.SeuratTransferWeights.Anchor;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class SeuratReciprocalAnchorsTest {
    private final double[][] a = {{11,71},{22,51},{33,21},{-16,-59},{-5,-99},{-34,-79}};
    private final double[][] b = {{11,22},{52,12},{23,-78},{-36,32},{-5,-8},{-24,22},{67,-38}};
    private final double[][] x = {{21,33},{42,-57},{43,3},{-6,-17},{-45,13},{-34,13}};
    private final double[][] y = {{11,84},{22,14},{33,-6},{-26,-66},{-5,-66},{-44,-56},{47,14}};

    @Test void unscaledSearchUsesEachOppositeBasisAndRawWithinRanks() {
        // Full distance matrices give shared counts 5,5,5,6,6,5,5 in this order.
        assertArrayEquals(new Anchor[]{
            new Anchor(0,0,0), new Anchor(1,2,0), new Anchor(1,6,0), new Anchor(2,1,1),
            new Anchor(3,4,1), new Anchor(5,5,0), new Anchor(5,3,0)
        }, SeuratAnchors.reciprocal(a,b,x,y,2,3,false));
    }

    @Test void pooledScalingAffectsOnlyCrossRanksAndPreservesOriginalScores() {
        var original = new SeuratReciprocalAnchorsTest();
        // Full distance matrices give 5,6,5,6,5,4,5,5. Type-7 cutoffs are 4.07 and 6.
        int[] refs = {0,1,1,2,2,3,5,5}, queries = {0,2,6,1,6,4,3,5};
        double mid = 0.93/1.93;
        double[] expected = {mid,1,mid,1,mid,0,mid,mid};
        var anchors = SeuratAnchors.reciprocal(a,b,x,y,2,3,true);
        assertEquals(expected.length,anchors.length);
        for (int i=0;i<expected.length;i++) {
            assertEquals(refs[i],anchors[i].reference());
            assertEquals(queries[i],anchors[i].query());
            assertEquals(expected[i],anchors[i].score(),1e-14);
        }
        assertArrayEquals(original.a,a);
        assertArrayEquals(original.b,b);
        assertArrayEquals(original.x,x);
        assertArrayEquals(original.y,y);
    }

    @Test void identicalBasesRecoverSharedSearchWithoutScaling() {
        assertArrayEquals(SeuratAnchors.find(a,b,2,3,false),
                SeuratAnchors.reciprocal(a,b,a,b,2,3,false));
    }

    @Test void rejectInvalidDimensionsRanksAndNonfiniteScores() {
        assertThrows(IllegalArgumentException.class, () -> SeuratAnchors.reciprocal(a,b,y,x,2,3,false));
        assertThrows(IllegalArgumentException.class, () -> SeuratAnchors.reciprocal(a,b,x,y,0,3,true));
        assertThrows(IllegalArgumentException.class, () -> SeuratAnchors.reciprocal(a,b,x,y,2,6,true));
        x[0] = new double[]{3};
        assertThrows(IllegalArgumentException.class, () -> SeuratAnchors.reciprocal(a,b,x,y,2,3,false));
        x[0] = new double[]{1,Double.NaN};
        assertThrows(IllegalArgumentException.class, () -> SeuratAnchors.reciprocal(a,b,x,y,2,3,true));
    }

    @Test void rejectConstantPooledComponentAndZeroLengthCellBeforeSearch() {
        for (var row : b) row[0]=1;
        for (var row : x) row[0]=1;
        assertTrue(assertThrows(IllegalArgumentException.class,
                () -> SeuratAnchors.reciprocal(a,b,x,y,2,3,true)).getMessage().contains("pooled SD"));
        x[0]=new double[]{0,0};
        assertTrue(assertThrows(IllegalArgumentException.class,
                () -> SeuratAnchors.reciprocal(a,b,x,y,2,3,true)).getMessage().contains("L2 norm"));
    }
}
