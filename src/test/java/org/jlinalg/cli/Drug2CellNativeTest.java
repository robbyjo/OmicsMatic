/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class Drug2CellNativeTest {
    @Test void meanRetainsInputSetOrderCountsMatchingFeatureCopiesAndDropsEmptySets() {
        String[] genes = {"B","A","C","A"};
        var sets = new LinkedHashMap<String,List<String>>();
        sets.put("AC",List.of("C","unknown","A","A")); sets.put("none",List.of("x")); sets.put("B",List.of("B"));
        var plan = Drug2CellNative.prepare(genes,sets,"mean",25,50,0,null);
        assertEquals(List.of("AC","B"),plan.setNames());
        assertEquals(List.of("none"),plan.droppedSets());
        assertEquals(List.of(List.of("A","C","A"),List.of("B")),plan.matchedGenes());
        assertArrayEquals(new double[]{4,5},plan.score(new double[]{5,2,3,7}),1e-12);
        assertArrayEquals(new double[]{4,5},plan.scoreSparse(new int[]{3,1,0,2,3},new double[]{4,2,5,3,3}),1e-12);
    }

    @Test void missingAndInfiniteValuesFollowMatrixProductZeroWeightRules() {
        var sets = new LinkedHashMap<String,List<String>>();
        sets.put("first",List.of("A"));sets.put("last",List.of("C"));
        var p = Drug2CellNative.prepare(new String[]{"A","B","C"},sets,"mean",25,50,0,null);
        assertArrayEquals(new double[]{Double.NaN,Double.NaN},p.score(new double[]{2,Double.NaN,1}));
        assertArrayEquals(new double[]{Double.NaN,Double.NaN},p.scoreSparse(new int[]{1},new double[]{Double.NaN}));
        assertArrayEquals(new double[]{Double.POSITIVE_INFINITY,Double.NaN},p.scoreSparse(new int[]{0},new double[]{Double.POSITIVE_INFINITY}));
        assertArrayEquals(new double[2],p.scoreSparse(new int[0],new double[0]));
    }

    @Test void tiedMeansUseMinimumRanksAndEquallyWeightDistinctOccupiedBins() {
        String[] genes={"a","b","c","d","e","f"};
        var p=Drug2CellNative.prepare(genes,Map.of("set",List.of("a","b","f")),"seurat",4,10,7,
                new double[]{1,1,3,4,5,6});
        // Bin width two: tied a,b have minimum rank 1 (bin 0), f has rank 6 (bin 3).
        double[] row={1,5,6,0,0,12};
        assertArrayEquals(new double[]{6-7.5},p.score(row),1e-12);
        assertArrayEquals(p.score(row),p.scoreSparse(new int[]{5,2,1,0},new double[]{12,6,5,1}),1e-12);
    }

    @Test void zeroRankBinWidthCombinesAllFiniteGenesInOneControlPool() {
        var p=Drug2CellNative.prepare(new String[]{"a","b","c"},Map.of("set",List.of("a")),"seurat",25,50,7,
                new double[]{1,2,3});
        assertArrayEquals(new double[]{-2},p.score(new double[]{1,3,5}),1e-12);
    }

    @Test void emptyControlsDistinguishImplicitSparseZerosAndExplicitZeros() {
        var p=Drug2CellNative.prepare(new String[]{"a","b"},Map.of("set",List.of("a")),"seurat",3,0,7,
                new double[]{1,2});
        assertTrue(Double.isNaN(p.score(new double[]{0,0})[0]));
        assertTrue(Double.isNaN(p.scoreSparse(new int[]{0},new double[]{0})[0]));
        assertEquals(0,p.scoreSparse(new int[0],new double[0])[0]);
    }
    @Test void nanGeneMeanIntroducesAnEmptyControlColumn() {
        var sets=new LinkedHashMap<String,List<String>>();
        sets.put("defined",List.of("a"));sets.put("undefined",List.of("b"));
        var p=Drug2CellNative.prepare(new String[]{"a","b"},sets,"seurat",3,4,2,new double[]{3,Double.NaN});
        assertArrayEquals(new double[]{Double.NaN,Double.NaN},p.score(new double[]{1,2}));
        assertArrayEquals(new double[]{0,Double.NaN},p.scoreSparse(new int[0],new double[0]));
    }

    @Test void denseAndSparseGeneMeansAccountForZerosMissingnessAndPrecision() {
        var dense=new Drug2CellNative.GeneMeans(3,true,false);
        dense.add(new double[]{16_777_216,Double.NaN,0});
        dense.add(new double[]{1,6,Double.NaN});
        dense.add(new double[]{-16_777_216,0,3});
        assertArrayEquals(new double[]{0,3,1.5},dense.finish());
        var sparse=new Drug2CellNative.GeneMeans(3,false,true);
        sparse.addSparse(new int[]{1,0,0},new double[]{Double.NaN,4,3});
        sparse.addSparse(new int[]{1,2},new double[]{6,Double.NaN});
        sparse.addSparse(new int[]{2},new double[]{3});
        assertArrayEquals(new double[]{7.0/3,3,1.5},sparse.finish(),1e-12);
    }

    @Test void allUnmatchedSetsProduceZeroLengthScoreVectors() {
        var p=Drug2CellNative.prepare(new String[]{"A"},Map.of("none",List.of("X")),"mean",25,50,0,null);
        assertTrue(p.setNames().isEmpty());
        assertArrayEquals(new double[0],p.score(new double[]{1}));
        assertEquals(List.of("none"),p.droppedSets());
    }

    @Test void malformedExpressionAxesFailBeforeScoring() {
        var p=Drug2CellNative.prepare(new String[]{"A"},Map.of("a",List.of("A")),"mean",25,50,0,null);
        assertThrows(IllegalArgumentException.class,()->p.score(new double[0]));
        assertThrows(IllegalArgumentException.class,()->p.scoreSparse(new int[]{2},new double[]{1}));
        assertThrows(IllegalArgumentException.class,()->p.scoreSparse(new int[]{0},new double[0]));
        assertThrows(IllegalArgumentException.class,()->Drug2CellNative.prepare(new String[]{"A"},Map.of(),"seurat",25,50,0,null));
    }
    @Test void seededControlsAreSharedAndCanIncludeTargetFeatures() {
        String[] genes = {"a","b","c","d","e","f","g","h","i","j"};
        double[] means = {1,2,3,4,5,6,7,8,9,10};
        var sets = Map.of("one",List.of("a"));
        var seed0 = Drug2CellNative.prepare(genes,sets,"seurat",2,2,0,means);
        var seed1 = Drug2CellNative.prepare(genes,sets,"seurat",2,2,1,means);
        assertEquals(-4.5, seed0.score(means)[0]);
        assertEquals(-5, seed1.score(means)[0]);
        var controlGene = Drug2CellNative.prepare(genes, Map.of("h",List.of("h")), "seurat",2,2,0,means);
        assertEquals(2.5,controlGene.score(means)[0]);
    }

    @Test void compressedColumnReductionKeepsItsOwnOrderAndFloat32Rounding() {
        double[] values = {16_777_216, 0, 1, Double.NaN, -16_777_216};
        assertEquals(.25, Drug2CellNative.cscColumnMean(values,5,true));
        var csr = new Drug2CellNative.GeneMeans(1,true,true);
        for (double value : values) csr.addSparse(new int[]{0},new double[]{value});
        assertEquals(0,csr.finish()[0]);
        int[] lengths = {9,130,217,8193,18431};
        double[] expected = {-5.589770846896702,-76.47809495192308,-151.08561347926266,-641.4120590748199,-654.1023276002387};
        for (int j = 0; j < lengths.length; j++) {
            double[] column = new double[lengths[j]];
            for (int i = 0; i < column.length; i++)
                column[i] = (i%3 == 0 ? 1 : -1) * ((i*17)%16253+1.0) / (i%13+1);
            assertEquals(expected[j],Drug2CellNative.cscColumnMean(column,column.length,true),1e-12);
        }
    }
}
