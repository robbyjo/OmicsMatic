/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import org.junit.jupiter.api.Test;
import org.jlinalg.singlecell.SeuratMultiIntegration.*;
import org.jlinalg.singlecell.SeuratTransferWeights.Anchor;
import org.jlinalg.singlecell.SeuratTransferWeights.Neighbor;
import static org.junit.jupiter.api.Assertions.*;

class SeuratMultiIntegrationTest {
    private final double[][][] data={{{0,4},{1,5},{3,6}},{{5,1},{6,1},{10,0}},
            {{3,8},{4,9},{8,7}},{{8,6},{9,7},{13,4}}};
    private final Anchor[] pairs={new Anchor(0,3,1),new Anchor(1,4,1),
            new Anchor(0,6,1),new Anchor(1,7,1),new Anchor(3,9,1),new Anchor(4,10,1),
            new Anchor(6,9,1),new Anchor(7,10,1)};
    private final int[][] tree={{-1,-2},{-3,-4},{1,2}};
    private final Settings options=new Settings(1,1,1,true,2,1,true);
    private final int[] features={0,1};

    // Every target uses only the first endpoint. Raw distances are supplied.
    private Neighbor[][] ranks(int step,int[] query,int k) {
        var result=new Neighbor[query.length][2];
        for (var row : result) {
            row[0]=new Neighbor(0,0);
            row[1]=new Neighbor(1,1);
        }
        return result;
    }

    @Test void bothBranchesCanContainCorrectedNegativeValues() throws Exception {
        var result=SeuratMultiIntegration.integrate(data,features,options,pairs,tree,this::ranks,step->{
            if (step.number()==3) {
                assertArrayEquals(new int[]{0,1,2,3,4,5},step.reference());
                assertArrayEquals(new int[]{6,7,8,9,10,11},step.query());
                assertEquals(4,step.localAnchors().length);
            }
        });
        double[][] x=result.integrated();
        // Dataset D first loses (5,-2) relative to C, then (3,4) relative to A.
        assertArrayEquals(new double[]{0,4},x[9],1e-12);
        assertArrayEquals(new double[]{5,2},x[11],1e-12);
        assertArrayEquals(new double[]{8,6},data[3][0]);
        assertNotSame(data[0][0],x[0]);
        assertArrayEquals(new int[]{0,2,2,0},result.pairCounts()[0]);
        data[1][2][0]=1;
        data[3][2][0]=1;
        var signed=SeuratMultiIntegration.integrate(data,features,options,pairs,tree,this::ranks,null);
        assertEquals(-4,signed.integrated()[5][0],1e-12);
        assertEquals(-7,signed.integrated()[11][0],1e-12);
    }

    @Test void queryEndpointMustParticipateInThisMerge() {
        assertThrows(IllegalArgumentException.class,()->SeuratMultiIntegration.integrate(
                data,features,options,pairs,tree,(step,query,k)->{
                    var rows=ranks(step,query,k);
                    rows[0][1]=new Neighbor(2,1);
                    return rows;
                },null));
    }

    @Test void refuseInferredTreeWithMissingPairsAndInvalidReplay() {
        assertThrows(IllegalArgumentException.class,()->SeuratMultiIntegration.integrate(
                data,features,options,pairs,null,null,null));
        assertThrows(IllegalArgumentException.class,()->SeuratMultiIntegration.integrate(
                data,features,options,pairs,null,this::ranks,null));
        assertThrows(IllegalArgumentException.class,()->SeuratMultiIntegration.integrate(
                data,features,options,pairs,tree,(step,query,k)->null,null));
        assertThrows(IllegalArgumentException.class,()->SeuratMultiIntegration.integrate(
                data,new int[]{0,0},options,pairs,tree,this::ranks,null));
    }

    @Test void mergeWithFewerPairsThanRequestedLowersKToPairCount() throws Exception {
        var larger=new Settings(1,1,1,true,5,1,true);
        SeuratMultiIntegration.integrate(new double[][][]{data[0],data[1]},features,larger,
                new Anchor[]{pairs[0],pairs[1]},new int[][]{{-1,-2}},(step,query,k)->{
                    assertEquals(2,k);
                    return ranks(step,query,k);
                },null);
    }
}
