/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import static org.jlinalg.singlecell.SeuratIntegration.integrate;
import static org.junit.jupiter.api.Assertions.*;

import org.jlinalg.singlecell.SeuratTransferWeights.Anchor;
import org.jlinalg.singlecell.SeuratTransferWeights.Neighbor;
import org.junit.jupiter.api.Test;

class SeuratIntegrationTest {
    private static final double EPS = 1e-13;

    private final Anchor[] anchors = {new Anchor(0,0,1), new Anchor(1,1,1)};
    private final Neighbor[][] neighbors = {
        {new Neighbor(0,0), new Neighbor(1,4)},
        {new Neighbor(1,0), new Neighbor(0,4)},
        {new Neighbor(0,1), new Neighbor(1,3)}
    };
    private final double[][] ref = {{3,1},{4,7}};
    private final double[][] query = {{1,3},{6,1},{1,1}};

    @Test void subtractsSignedQueryMinusReferenceOffsetsWithoutClippingOrMutatingInputs() {
        var result = integrate(ref,query,anchors,neighbors,1);
        assertEquals(3,result.corrected().length);
        assertEquals(3,result.corrections().length);
        assertArrayEquals(new double[]{-2,2},result.corrections()[0],EPS);
        assertArrayEquals(new double[]{2,-6},result.corrections()[1],EPS);
        assertArrayEquals(ref[0],result.corrected()[0],EPS);
        assertArrayEquals(ref[1],result.corrected()[1],EPS);
        // An unanchored target uses the anchored query profile in the offset.
        assertArrayEquals(new double[]{-2,2},result.corrections()[2],EPS);
        assertArrayEquals(new double[]{3,-1},result.corrected()[2],EPS);
        assertArrayEquals(new double[][]{{3,1},{4,7}},ref);
        assertArrayEquals(new double[][]{{1,3},{6,1},{1,1}},query);
    }

    @Test void repeatedEndpointExpandsToTwoDistinctAnchorRowsBeforeWeighting() {
        double[][] refs = {{1,7},{3,2},{7,1}};
        double[][] q = {{3,0},{9,6},{0,1}};
        Anchor[] pairs = {new Anchor(0,0,1), new Anchor(1,1,1), new Anchor(2,0,1)};
        var result = integrate(refs,q,pairs,neighbors,1);
        assertArrayEquals(new int[]{0,2,3,5},result.weights().pointers());
        assertArrayEquals(new int[]{0,2,1,0,2},result.weights().rows());
        assertArrayEquals(new double[]{.5,.5,1,.5,.5},result.weights().weights(),EPS);
        // The mean of (2,-7) and (-4,-1) is (-1,-4).
        assertArrayEquals(new double[]{-1,-4},result.corrections()[0],EPS);
        assertArrayEquals(new double[]{4,4},result.corrected()[0],EPS);
        assertArrayEquals(new double[]{3,2},result.corrected()[1],EPS);
        assertArrayEquals(new double[]{1,5},result.corrected()[2],EPS);
    }

    @Test void unequalKernelWeightsApplyToOffsetsInAnchorOrder() {
        Anchor[] pairs = {new Anchor(1,1,.5), new Anchor(0,0,1), new Anchor(0,2,1)};
        Neighbor[][] nn = {
            {new Neighbor(0,0), new Neighbor(1,2), new Neighbor(2,4)},
            {new Neighbor(1,0), new Neighbor(2,2), new Neighbor(0,4)},
            {new Neighbor(2,0), new Neighbor(1,2), new Neighbor(0,4)}
        };
        var result = integrate(ref,query,pairs,nn,2);
        double first = 1-Math.exp(-.25), second = 1-Math.exp(-1);
        double a = first/(first+second), b = second/(first+second);
        assertEquals(0,result.weights().rows()[0]);
        assertEquals(1,result.weights().rows()[1]);
        assertEquals(a,result.weights().weights()[0],EPS);
        assertEquals(b,result.weights().weights()[1],EPS);
        assertArrayEquals(new double[]{2*a-2*b,-6*a+2*b},result.corrections()[0],EPS);
        assertArrayEquals(new double[]{1-2*a+2*b,3+6*a-2*b},result.corrected()[0],EPS);
    }

    @Test void rejectsRaggedMismatchedAndInvalidLogNormalizedValues() {
        assertThrows(IllegalArgumentException.class, () -> integrate(new double[][]{{1},{1,2}},query,anchors,neighbors,1));
        assertThrows(IllegalArgumentException.class, () -> integrate(new double[][]{{1},{2}},query,anchors,neighbors,1));
        assertThrows(IllegalArgumentException.class, () -> integrate(ref,new double[][]{{1,1},{1,2}},anchors,neighbors,1));
        query[2][0] = -1;
        assertThrows(IllegalArgumentException.class, () -> integrate(ref,query,anchors,neighbors,1));
        query[2][0] = Double.NaN;
        assertThrows(IllegalArgumentException.class, () -> integrate(ref,query,anchors,neighbors,1));
    }

    @Test void rejectsInvalidKernelAndOverflowAtAnUnanchoredTarget() {
        assertThrows(IllegalArgumentException.class, () -> integrate(ref,query,anchors,neighbors,0));
        Anchor[] duplicate = {anchors[0],anchors[1],anchors[0]};
        assertThrows(IllegalArgumentException.class, () -> integrate(ref,query,duplicate,neighbors,1));
        ref[0][0] = Double.MAX_VALUE;
        query[2][0] = Double.MAX_VALUE;
        assertThrows(IllegalArgumentException.class, () -> integrate(ref,query,anchors,neighbors,1));
    }
}
