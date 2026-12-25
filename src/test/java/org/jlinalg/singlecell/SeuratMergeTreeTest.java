/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import static org.jlinalg.singlecell.SeuratMergeTree.infer;
import static org.jlinalg.singlecell.SeuratMergeTree.orient;
import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;

class SeuratMergeTreeTest {
    @Test void tiedDistancesKeepTheFirstSlotAndPutSingletonsBeforeGroups() {
        int[] sizes = {12,12,12,12};
        int[][] counts = {{0,3,3,3},{3,0,3,3},{3,3,0,3},{3,3,3,0}};
        int[][] tree = infer(sizes, counts);
        assertArrayEquals(new int[][]{{-1,-2},{-3,1},{-4,2}}, tree);
        assertArrayEquals(new int[][]{{-1,-2},{1,-3},{2,-4}}, orient(sizes, tree, false));
        assertArrayEquals(new int[][]{{-1,-2},{-3,1},{-4,2}}, tree);
    }

    @Test void normalizesByTheSmallerCellCountBeforeChoosingTheClosestPair() {
        // Two anchors per ten cells beat 199 per thousand.
        int[] sizes = {1000,10,1000};
        int[][] counts = {{0,2,199},{2,0,1},{199,1,0}};
        assertArrayEquals(new int[][]{{-1,-2},{-3,1}}, infer(sizes, counts));
        assertArrayEquals(new int[][]{{0,2,199},{2,0,1},{199,1,0}}, counts);
        assertArrayEquals(new int[]{1000,10,1000}, sizes);
    }

    @Test void completeLinkageUsesTheMostDistantCrossPair() {
        int[][] counts = {{0,10,9,1},{10,0,1,1},{9,1,0,4},{1,1,4,0}};
        // Dataset 3 is close to 1 but far from 2, so it merges with 4 first.
        assertArrayEquals(new int[][]{{-1,-2},{-3,-4},{1,2}}, infer(new int[]{20,20,20,20}, counts));
    }

    @Test void earlierGroupPrecedesLaterGroupEvenWhenItsInputSlotIsLarger() {
        int[][] counts = {
            {0,2,2,8,1},
            {2,0,1,2,11},
            {2,1,0,8,1},
            {8,2,8,0,1},
            {1,11,1,1,0}
        };
        int[] sizes = {100,100,100,100,100};
        int[][] tree = infer(sizes, counts);
        assertArrayEquals(new int[][]{{-2,-5},{-1,-4},{-3,2},{1,3}}, tree);
        assertArrayEquals(new int[][]{{-2,-5},{-1,-4},{2,-3},{3,1}}, orient(sizes, tree, false));
    }

    @Test void handlesLargeAnchorCountsAndGroupTotalsWithoutIntegerOverflow() {
        int max = Integer.MAX_VALUE;
        int[][] counts = {{0,200,max},{200,0,200},{max,200,0}};
        assertArrayEquals(new int[][]{{-1,-3},{-2,1}}, infer(new int[]{max,max,max}, counts));
        int[] sizes = {max,max,1,3};
        int[][] manual = {{-3,-4},{-2,-1},{1,2}};
        assertArrayEquals(new int[][]{{-4,-3},{-2,-1},{2,1}}, orient(sizes, manual, false));
        int[][] preserved = orient(sizes, manual, true);
        assertArrayEquals(new int[][]{{-3,-4},{-2,-1},{1,2}}, preserved);
        assertNotSame(manual, preserved);
        for (int i = 0; i < manual.length; i++) assertNotSame(manual[i], preserved[i]);
    }

    @Test void preservesManualTiesBetweenANestedGroupAndALeaf() {
        int[][] manual = {{-1,-2},{-3,1}};
        assertArrayEquals(new int[][]{{-2,-1},{-3,1}}, orient(new int[]{3,5,8}, manual, false));
        assertArrayEquals(new int[][]{{-1,-2}}, infer(new int[]{3,5}, new int[][]{{0,1},{1,0}}));
    }

    @Test void requiresCompleteSymmetricCountsForInferenceOnly() {
        int[] sizes = {8,8,8};
        int[][] incomplete = {{0,1,0},{1,0,2},{0,2,0}};
        var missing = assertThrows(IllegalArgumentException.class, () -> infer(sizes, incomplete));
        assertTrue(missing.getMessage().contains("1 and 3"));
        assertArrayEquals(new int[][]{{-2,-3},{1,-1}}, orient(sizes, new int[][]{{-2,-3},{-1,1}}, false));
        int[] two = {3,3};
        assertThrows(IllegalArgumentException.class, () -> infer(two, null));
        assertThrows(IllegalArgumentException.class, () -> infer(two, new int[][]{{0,1}}));
        assertThrows(IllegalArgumentException.class, () -> infer(two, new int[][]{{0,1},null}));
        assertThrows(IllegalArgumentException.class, () -> infer(two, new int[][]{{0},{1,0}}));
        assertThrows(IllegalArgumentException.class, () -> infer(two, new int[][]{{1,2},{2,0}}));
        assertThrows(IllegalArgumentException.class, () -> infer(two, new int[][]{{0,-1},{-1,0}}));
        assertThrows(IllegalArgumentException.class, () -> infer(two, new int[][]{{0,1},{2,0}}));
    }

    @Test void rejectsInvalidCellCountsAndMalformedTreesEvenWhenPreservingOrder() {
        for (int[] sizes : new int[][]{null, {}, {1}, {2,0}, {-1,3}}) {
            assertThrows(IllegalArgumentException.class, () -> infer(sizes, new int[][]{{0,1},{1,0}}));
            assertThrows(IllegalArgumentException.class, () -> orient(sizes, new int[][]{{-1,-2}}, true));
        }
        int[] sizes = {10,20,30,40};
        for (int[][] tree : new int[][][]{
                null, {{-1,-2},{-3,1}}, {{-1,-2},{-3,1},{-4,2},{1,3}},
                {{-1,-2},null,{-4,2}}, {{-1,-2},{-3,1},{-4,2,1}},
                {{-1,-1},{-3,1},{-4,2}}, {{-1,-2},{-3,1},{-1,2}},
                {{-1,-2},{-3,1},{1,2}}, {{-1,-2},{-3,-4},{2,2}},
                {{-1,-2},{-3,2},{-4,1}}, {{-1,2},{-3,1},{-4,-2}},
                {{-1,0},{-3,1},{-4,2}}, {{-1,-5},{-3,1},{-4,2}},
                {{-1,Integer.MIN_VALUE},{-3,1},{-4,2}}, {{-1,-2},{-3,1},{-4,Integer.MAX_VALUE}}
        }) {
            assertThrows(IllegalArgumentException.class, () -> orient(sizes, tree, true));
            assertThrows(IllegalArgumentException.class, () -> orient(sizes, tree, false));
        }
    }
}
