package org.jlinalg.plot;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class PheatmapPreparationTest {
    private static final double NA = Double.NaN;
    private static final String[] COLORS = {"low","high"};
    private static final double[] CUTS = {-1,0,1};

    private static PheatmapPreparation.Result prepare(double[][] x, String scale, boolean cluster, String metric) {
        return PheatmapPreparation.prepare(x,scale,cluster,false,metric,"euclidean",
                "complete",COLORS,CUTS,"missing");
    }

    @Test void measuredSampleStandardDeviationAcrossBothAxes() {
        double[][] x = {{1,2,3,NA},{2,4,6,NA},{3,6,9,NA}};
        var row = prepare(x,"row",false,"euclidean");
        assertArrayEquals(new double[]{-1,0,1,NA},row.values()[1]);
        var col = prepare(x,"column",false,"euclidean");
        assertArrayEquals(new double[]{-1,-1,-1,NA},col.values()[0]);
        assertArrayEquals(new double[]{1,2,3,NA},x[0]);
        assertNull(col.rowTree());
        assertArrayEquals(new int[]{0,1,2,3},col.columnOrder());
    }

    @Test void rightClosedCutWithClampedOutliersAndUndefinedScale() {
        var p = prepare(new double[][]{{-10,-1,0,Math.nextUp(0.0),1,10,NA}},"none",false,"euclidean");
        assertArrayEquals(new String[]{"low","low","low","high","high","high","missing"},p.colors()[0]);
        var constant = prepare(new double[][]{{4,4,NA},{NA,3,NA}},"row",false,"euclidean");
        assertArrayEquals(new String[]{"missing","missing","missing"},constant.colors()[0]);
        assertArrayEquals(constant.colors()[0],constant.colors()[1]);
        assertThrows(IllegalArgumentException.class,()->PheatmapPreparation.prepare(new double[][]{{1,1}},
                "none",false,false,"euclidean","euclidean","complete",null,null,"gray"));
    }

    @Test void hclustPreservesStockTiesAndMergeSignConvention() {
        double[][] x = {{0,0},{1,1},{0,1},{1,0},{2,0}};
        var tree = prepare(x,"none",true,"euclidean").rowTree();
        assertArrayEquals(new int[][]{{-1,-3},{-2,-4},{1,2},{-5,3}},tree.merge());
        assertArrayEquals(new int[]{4,0,2,1,3},tree.order());
        assertArrayEquals(new double[]{1,1,Math.sqrt(2),Math.sqrt(5)},tree.height(),1e-15);
    }

    @Test void pairwiseMissingDistanceAndUndefinedCases() {
        double[][] x = {{0,NA,1},{2,3,1}};
        assertEquals(Math.sqrt(6),prepare(x,"none",true,"euclidean").rowTree().height()[0],1e-15);
        assertEquals(3,prepare(x,"none",true,"manhattan").rowTree().height()[0],1e-15);
        assertEquals(2,prepare(x,"none",true,"maximum").rowTree().height()[0],1e-15);
        assertEquals(.5,prepare(x,"none",true,"binary").rowTree().height()[0],1e-15);
        assertThrows(IllegalArgumentException.class,()->prepare(x,"none",true,"correlation"));
        assertThrows(IllegalArgumentException.class,()->prepare(new double[][]{{0,0},{0,0}},"none",true,"canberra"));
        assertThrows(IllegalArgumentException.class,()->prepare(new double[][]{{1,1},{3,4}},"none",true,"correlation"));
        assertThrows(IllegalArgumentException.class,()->prepare(new double[][]{{1,NA},{NA,2}},"none",true,"euclidean"));
    }

    @Test void rgbInterpolationTruncatesAndPreservesExactStops() {
        assertArrayEquals(new String[]{"#005F73","#7FAFB9","#FFFFFF","#D68F88","#AE2012"},
                PheatmapPreparation.colorRamp(new String[]{"#005F73","#FFFFFF","#AE2012"},5));
        assertArrayEquals(new String[]{"#AE2012","#AE2012"},
                PheatmapPreparation.colorRamp(new String[]{"#ae2012"},2));
        assertThrows(IllegalArgumentException.class,()->PheatmapPreparation.colorRamp(new String[]{"invalid"},2));
    }
}
