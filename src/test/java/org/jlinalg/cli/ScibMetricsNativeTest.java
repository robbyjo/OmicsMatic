/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class ScibMetricsNativeTest {
    @Test void analyticalPerCellWidthsAndBinaryScores() {
        double[][] x = {{0},{2},{8},{10}};
        String[] labels = {"left","left","right","right"}, batches = {"A","B","A","B"};
        var scores = ScibMetricsNative.silhouettes(x,labels,batches,null,true);
        double raw = ((7.0/9) + (5.0/7))/2;
        assertEquals((raw+1)/2, scores.label(), 2e-7);
        assertEquals(scores.label(), scores.isolated(), 2e-7);
        assertEquals(2, scores.isolatedLabelCount());
        assertEquals(0, scores.eligibleBatchLabels());
        assertTrue(Double.isNaN(scores.batch()));
        var unscaled = ScibMetricsNative.silhouettes(x,labels,batches,null,false);
        assertEquals(raw, unscaled.label(), 2e-7);
        assertEquals(scores.isolated(), unscaled.isolated());
    }

    @Test void eligibleBatchScoresAreAveragedByLabelAndIsolatedScoresUseAllCells() {
        double[][] x = {{0},{2},{10},{10},{12},{20},{40},{40},{40},{40}};
        String[] labels = {"a","a","a","b","b","b","b","b","c","c"};
        String[] batches = {"x","x","y","x","x","y","y","y","only","only"};
        var got = ScibMetricsNative.silhouettes(x,labels,batches,null,true);
        double first = 1 - (.8+.75)/3;
        double second = 1 - (Math.abs(1-2.0/(70.0/3)) + Math.abs(1-2.0/(64.0/3)) +
            Math.abs((9.0-20)/20) + 2*Math.abs((29.0-10)/29))/5;
        assertEquals((first+second)/2,got.batch(),2e-7);
        assertEquals(2,got.eligibleBatchLabels());
        assertEquals(1,got.isolatedLabelCount());
        assertEquals(binaryScore(x,labels,"c"),got.isolated(),3e-7);
        assertTrue(Double.isNaN(ScibMetricsNative.silhouettes(x,labels,batches,0,true).isolated()));
    }

    private static double binaryScore(double[][] x,String[] truth,String target) {
        double total=0;
        for(int i=0;i<x.length;i++) {
            double a=0,b=0;
            int own=0,other=0;
            for(int j=0;j<x.length;j++) if(i!=j) {
                double d=Math.abs(x[i][0]-x[j][0]);
                if(truth[i].equals(target)==truth[j].equals(target)){a+=d;own++;}
                else{b+=d;other++;}
            }
            total+=own==0 || other==0 ? 0 : (b/other-a/own)/Math.max(b/other,a/own);
        }
        return (1+total/x.length)/2;
    }

    @Test void constantAndOneGroupEmbeddingsYieldNeutralLabelScores() {
        var s=ScibMetricsNative.silhouettes(new double[][]{{1},{1},{1}},
            new String[]{"a","a","b"},new String[]{"x","x","y"},null,true);
        assertEquals(.5,s.label());
        assertEquals(.5,s.isolated());
        assertTrue(Double.isNaN(s.batch()));
        assertEquals(.5, ScibMetricsNative.silhouettes(new double[][]{{1},{2}},
            new String[]{"a","a"},new String[]{"x","y"},null,true).label());
    }

    @Test void componentFractionUsesStrongDirectionWithinEachCellType() {
        int[] ptr={0,1,3,4,5},idx={1,0,2,3,0}; String[] labels={"a","a","a","b"};
        assertEquals((2.0/3+1)/2,ScibMetricsNative.graphConnectivity(ptr,idx,labels),1e-15);
        assertEquals(.5,ScibMetricsNative.graphConnectivity(new int[]{0,1,1},new int[]{1},new String[]{"a","a"}));
        assertTrue(Double.isNaN(ScibMetricsNative.graphConnectivity(new int[]{0},new int[0],new String[0])));
    }

    @Test void iterativeSearchHandlesLongDirectedGraphs() {
        int n=24000;
        int[] ptr=new int[n+1],indices=new int[n-1];
        String[] labels=new String[n];
        Arrays.fill(labels,"a");
        for(int i=0;i<n-1;i++){ptr[i+1]=i+1;indices[i]=i+1;}
        ptr[n]=n-1;
        assertEquals(1.0/n,ScibMetricsNative.graphConnectivity(ptr,indices,labels));
    }

    @Test void externalAgreementHandlesPermutationDegeneracyAndDiscordance() {
        String[] truth={"A","A","B","B"};
        assertEquals(new ScibMetricsNative.Agreement(1,1),
            ScibMetricsNative.clusterAgreement(truth,new String[]{"1","1","0","0"}));
        var cross=ScibMetricsNative.clusterAgreement(truth,new String[]{"x","y","x","y"});
        assertEquals(0,cross.nmi(),1e-15);
        assertEquals(-.5,cross.ari());
        assertEquals(new ScibMetricsNative.Agreement(0,0),
            ScibMetricsNative.clusterAgreement(truth,new String[]{"x","x","x","x"}));
        assertEquals(new ScibMetricsNative.Agreement(1,1), ScibMetricsNative.clusterAgreement(new String[0],new String[0]));
    }

    @Test void malformedDimensionsAndMissingLabelsAreDiagnosed() {
        assertThrows(IllegalArgumentException.class,()->ScibMetricsNative.graphConnectivity(
            new int[]{0,2,1},new int[]{0},new String[]{"a","b"}));
        assertThrows(IllegalArgumentException.class,()->ScibMetricsNative.graphConnectivity(
            new int[]{0,1},new int[]{5},new String[]{"a"}));
        assertThrows(IllegalArgumentException.class,()->ScibMetricsNative.clusterAgreement(
            new String[]{null},new String[]{"a"}));
        assertThrows(IllegalArgumentException.class,()->ScibMetricsNative.silhouettes(
            new double[][]{{Double.NaN}},new String[]{"a"},new String[]{"b"},null,true));
    }
}
