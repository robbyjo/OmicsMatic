/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

final class TissueNativeTest {
    @Test void spatialGraphRowsAreIncomingNeighborsAndKeepDiagonal() throws Exception {
        var g=TissueGraph.build(new double[][]{{0,0},{1,0},{3,0},{10,0}},1,"fixed_radius",3);
        var rows=g.rows().stream().map(row->row.stream().map(TissueGraph.Edge::to).toList()).toList();
        assertEquals(List.of(List.of(0,1),List.of(0,1,2),List.of(2),List.of(3)),rows);
        assertEquals(0,g.ties());
        assertTrue(TissueGraph.build(new double[][]{{0,0},{1,0},{-1,0}},1,"fixed",Double.NaN).ties()>0);
    }

    @Test void weightedDeviationUsesTheCenterAndHistoricalAdjacency() throws Exception {
        List<List<TissueGraph.Edge>> rows=List.of(List.of(new TissueGraph.Edge(0,1,0),new TissueGraph.Edge(1,2,1)),
                List.of(new TissueGraph.Edge(1,1,0)));
        var graph=new TissueGraph.Graph(rows,Double.NaN,0);
        var x=new double[][]{{1},{4}};
        var v=TissueCalibration.variability(x,graph,"spatial_connectivities",false,false,true,x);
        assertEquals(1+Math.sqrt(6),v[0][0],1e-12);assertEquals(1,v[1][0]);
        v=TissueCalibration.variability(x,graph,"uniform",true,true,false,x);
        assertEquals(Math.sqrt(49.0/2)/4.5,v[0][0],1e-12);
    }

    @Test void signedFinitePoolsUseLinearQuantileAndSkipZeroResiduals() {
        int n=201;double[][] g=new double[n][2], y=new double[n][1], scale=new double[n][2],groups=new double[n][2];
        for (int i=0;i<n;i++) {
            Arrays.fill(g[i],3);Arrays.fill(scale[i],1);
            y[i][0]=3+(i<100 ? -2*(i+1):i<200 ? i-99:0);
            groups[i][0]=i<12?1:2; groups[i][1]=8;
        }
        groups[n-1][1]=Double.NaN;
        var f=TissueCalibration.intervals(g,y,new int[]{0},scale,groups,.2,false);
        assertEquals(1,f.missingGroups());assertEquals(0,f.upper()[200][1]);
        assertTrue(f.thresholds().get(1.0).pooled());assertTrue(f.thresholds().get(8.0).pooled());
        assertEquals(100,f.thresholds().get(8.0).lowCount());
        assertEquals(3-162.38,f.lower()[0][1],1e-12);assertEquals(3+81.19,f.upper()[0][1],1e-12);
        assertEquals(0,f.scores()[200][0]);
    }

    @Test void insufficientFiniteSampleQuantileRemainsUndefined() {
        var f=TissueCalibration.intervals(new double[][]{{1,2},{2,3}},new double[][]{{2},{4}},new int[]{0},
                new double[][]{{1,1},{1,1}},new double[][]{{0,0},{0,0}},.01,true);
        assertTrue(Double.isNaN(f.lower()[0][1]));assertEquals(4,f.nonfiniteBounds());
    }

    @Test void groupLabelsFollowGeneThenWithinGeneCellPartitions() throws Exception {
        double[][] x={{1,2,9,8},{1,2,7,9},{2,1,8,8},{8,9,2,1},{9,8,1,2},{9,9,1,1}};
        var f=TissueGrouping.group(x,false,"kmeans_gene_cell","2","2",0,0,new SpageRandomState(444));
        for (int i=0;i<x.length;i++) {
            assertEquals(f.labels()[i][0],f.labels()[i][1]);assertEquals(f.labels()[i][2],f.labels()[i][3]);
            assertNotEquals(f.labels()[i][0],f.labels()[i][3]);
        }
        assertNotEquals(f.labels()[0][0],f.labels()[5][0]);
    }

    @Test void tiedKdTreeMatchesThePinnedSklearnLinuxIndex() throws Exception {
        double[][] xy=new double[120][2];
        for(int i=0;i<120;i++){xy[i][0]=(i%60)*7%31;xy[i][1]=(i%60)*13%29;}
        var g=TissueGraph.build(xy,7,"fixed",Double.NaN);
        var rows=new StringBuilder();
        for (int i=0;i<120;i++) for (var e:g.rows().get(i)) rows.append(i).append(',').append(e.to()).append('\n');
        var hash=java.security.MessageDigest.getInstance("SHA-256").digest(rows.toString().getBytes(java.nio.charset.StandardCharsets.UTF_8));
        assertEquals("ead6943e311c1fb1c50b4d0f75c7110bac0e6ff3cfb263ed1a95e4c145225e24",HexFormat.of().formatHex(hash));
    }

    @Test void pooledTestRetainsBetweenAndWithinImputationComponents() {
        double[] v=TissueMi.pool(new double[][]{{1},{2},{3}},new double[][]{{.1},{.2},{.3}},0);
        assertEquals(.2,v[2],1e-14);assertEquals(1,v[3],1e-14);assertEquals(2,v[4],1e-14);
        assertEquals(2/Math.sqrt(.2+4.0/3),v[0],1e-14);
        assertEquals(2*Math.pow(1.15,2),v[5],1e-14);
        assertTrue(v[1]>0 && v[1]<1);
    }
}
