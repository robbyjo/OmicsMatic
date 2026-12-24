/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import static org.jlinalg.singlecell.SeuratTransferWeights.transfer;
import static org.junit.jupiter.api.Assertions.*;

import java.util.Arrays;
import org.jlinalg.singlecell.SeuratTransferWeights.Anchor;
import org.jlinalg.singlecell.SeuratTransferWeights.Neighbor;
import org.junit.jupiter.api.Test;

class SeuratTransferWeightsTest {
    private static final double EPS = 1e-14;

    private static Neighbor n(int query, double distance) {
        return new Neighbor(query, distance);
    }

    private static Anchor[] twoAnchors() {
        return new Anchor[]{new Anchor(0, 0, 1), new Anchor(1, 1, 1)};
    }

    private static Neighbor[][] twoQueries() {
        return new Neighbor[][]{{n(0, 0), n(1, 2)}, {n(1, 0), n(0, 2)}};
    }

    @Test void expandsInRankAndOccurrenceOrderBeforeNormalizingInAnchorOrder() {
        Anchor[] anchors = {
            new Anchor(0, 1, 1), new Anchor(1, 0, .2), new Anchor(2, 1, 0),
            new Anchor(3, 2, .7), new Anchor(4, 1, .5), new Anchor(5, 1, 1)
        };
        Neighbor[][] neighbors = {
            {n(0, 0), n(1, 1), n(2, 4)},
            {n(1, 0), n(2, 3), n(0, 4)},
            {n(2, 0), n(0, 2), n(1, 5)}
        };
        int[] classes = {1, -1, 0, 2, 0, 3};
        double[][] values = {{10, -1}, {-5, 1}, {500, 9}, {3, -6}, {1, 0}, {1000, 1000}};
        var result = transfer(classes, 4, values, anchors, neighbors, 2);

        // Target 0 expands to rows 1,0,2. Row 2's zero score consumes
        // the third slot. The radius is still 4 from the third distinct cell.
        // Target 1 takes rows 0,2,4 from one cell and never reaches row 5.
        // Target 2's third distinct cell is exactly on the radius.
        assertArrayEquals(new int[]{0, 2, 4, 6}, result.pointers());
        assertArrayEquals(new int[]{0, 1, 0, 4, 1, 3}, result.rows());
        double a = .7442960107078745, b = .2557039892921254;
        double c = .6163482688094493, d = .3836517311905507;
        double e = .1834235461918586, f = .8165764538081414;
        assertArrayEquals(new double[]{a, b, c, d, e, f}, result.weights(), EPS);
        assertArrayEquals(new double[]{b, 0, e}, result.missingWeight(), EPS);
        assertArrayEquals(new double[]{0, a, 0, 0}, result.scores()[0], EPS);
        assertArrayEquals(new double[]{d, c, 0, 0}, result.scores()[1], EPS);
        assertArrayEquals(new double[]{0, 0, f, 0}, result.scores()[2], EPS);
        // A reference lacking a categorical label still transfers both features.
        assertArrayEquals(new double[]{10*a-5*b, b-a}, result.values()[0], EPS);
        assertArrayEquals(new double[]{10*c+d, -c}, result.values()[1], EPS);
        assertArrayEquals(new double[]{3*f-5*e, e-6*f}, result.values()[2], EPS);

        var narrow = transfer(classes, 4, null, anchors, neighbors, .5);
        assertEquals(.786617097681699, narrow.weights()[0], EPS);
        assertNull(narrow.values());
    }

    @Test void equalDistancesPreserveSuppliedRanksWhenExpansionCutsThroughATie() {
        Anchor[] anchors = {
            new Anchor(0, 0, 1), new Anchor(1, 1, 1), new Anchor(2, 1, 1),
            new Anchor(3, 0, 1), new Anchor(4, 2, 1)
        };
        Neighbor[][] neighbors = {
            {n(0, 0), n(1, 1), n(2, 2)},
            {n(1, 0), n(0, 1), n(2, 2)},
            {n(2, 0), n(0, 1), n(1, 2)},
            {n(1, 1), n(0, 1), n(2, 2)},
            {n(0, 1), n(1, 1), n(2, 2)}
        };
        int[] classes = {2, 1, 3, 2, 0};
        var result = transfer(classes, 4, null, anchors, neighbors, 1);
        int[] ptr = result.pointers();
        assertArrayEquals(new int[]{0, 1, 2}, Arrays.copyOfRange(result.rows(), ptr[3], ptr[4]));
        assertArrayEquals(new int[]{0, 1, 3}, Arrays.copyOfRange(result.rows(), ptr[4], ptr[5]));
        assertArrayEquals(new double[]{0, 1.0/3, 1.0/3, 1.0/3}, result.scores()[3], EPS);
        assertEquals(1, ReferenceLabelScores.firstMaximum(result.scores()[3]));
        assertEquals(2, ReferenceLabelScores.firstMaximum(result.scores()[4]));
        assertEquals(n(1, 1), neighbors[3][0]);
    }

    @Test void missingClassMassIsNeitherAssignedNorRenormalized() {
        var result = transfer(new int[]{-1, 1, 0}, 2, null, twoAnchors(), twoQueries(), 1);
        assertArrayEquals(new int[]{0, 1, 2}, result.pointers());
        assertArrayEquals(new int[]{0, 1}, result.rows());
        assertArrayEquals(new double[]{1, 1}, result.weights(), EPS);
        assertArrayEquals(new double[]{1, 0}, result.missingWeight(), EPS);
        assertArrayEquals(new double[]{0, 0}, result.scores()[0], EPS);
        assertEquals(0, ReferenceLabelScores.firstMaximum(result.scores()[0]));
        assertArrayEquals(new double[]{0, 1}, result.scores()[1], EPS);
    }

    @Test void sameReferenceCanAnchorDifferentQueryCells() {
        Anchor[] anchors = {new Anchor(0, 1, .8), new Anchor(0, 0, .4)};
        var result = transfer(new int[]{1}, 2, new double[][]{{-2}}, anchors, twoQueries(), 1);
        assertArrayEquals(new int[]{1, 0}, result.rows());
        for (int i = 0; i < 2; i++) {
            assertArrayEquals(new double[]{0, 1}, result.scores()[i], EPS);
            assertArrayEquals(new double[]{-2}, result.values()[i], EPS);
        }
    }

    private static IllegalArgumentException reject(Anchor[] anchors, Neighbor[][] neighbors) {
        return assertThrows(IllegalArgumentException.class,
                () -> transfer(new int[]{0, 1}, 2, null, anchors, neighbors, 1));
    }

    @Test void rejectsUndefinedRadiusAndMassWithTargetIndex() {
        Neighbor[][] neighbors = twoQueries();
        neighbors[1] = new Neighbor[]{n(1, 0), n(0, 0)};
        String reason = reject(twoAnchors(), neighbors).getMessage();
        assertTrue(reason.contains("Query index 1") && reason.contains("distance"), reason);
        neighbors[1] = new Neighbor[]{n(0, 2), n(1, 2)};
        reason = reject(twoAnchors(), neighbors).getMessage();
        assertTrue(reason.contains("Query index 1") && reason.contains("mass"), reason);
        // 1 - exp(-tiny) is exactly zero in the original double calculation.
        for (double score : new double[]{0, 1e-22}) {
            Anchor[] anchors = {new Anchor(0, 0, 1), new Anchor(1, 1, score)};
            reason = reject(anchors, twoQueries()).getMessage();
            assertTrue(reason.contains("Query index 1") && reason.contains("mass"), reason);
        }
    }

    @Test void rejectsInvalidRanksEvenAfterFirstCellFillsAllSlots() {
        Anchor[] anchors = {new Anchor(0, 0, 1), new Anchor(1, 0, .4), new Anchor(0, 1, .8)};
        for (Neighbor bad : new Neighbor[]{null, n(0, 2), n(-1, 2), n(3, 2), n(2, 2),
                                         n(1, -1), n(1, .5), n(1, Double.NaN), n(1, Double.POSITIVE_INFINITY)}) {
            Neighbor[][] neighbors = {twoQueries()[0], twoQueries()[1], {n(0, 1), bad}};
            String reason = reject(anchors, neighbors).getMessage();
            assertTrue(reason.contains("Query index 2"), reason);
        }
    }

    @Test void requiresEnoughDistinctAnchoredQueriesAndConsistentWidths() {
        reject(twoAnchors(), null);
        reject(twoAnchors(), new Neighbor[0][]);
        reject(twoAnchors(), new Neighbor[][]{null, null});
        reject(twoAnchors(), new Neighbor[][]{{n(0, 1)}, {n(1, 1)}});
        reject(twoAnchors(), new Neighbor[][]{twoQueries()[0], {n(0, 1)}});
        reject(twoAnchors(), new Neighbor[][]{twoQueries()[0], null});
        Anchor[] oneCell = {new Anchor(0, 0, 1), new Anchor(1, 0, .4)};
        assertTrue(reject(oneCell, twoQueries()).getMessage().contains("distinct"));
    }

    @Test void validatesEveryAnchorIncludingThoseOutsideTheWeightCutoff() {
        reject(null, twoQueries());
        reject(new Anchor[0], twoQueries());
        Anchor[] valid = twoAnchors();
        for (Anchor bad : new Anchor[]{null, new Anchor(0, 0, .2), new Anchor(0, -1, 1),
                new Anchor(0, 2, 1), new Anchor(2, 1, 1), new Anchor(-1, 1, 1), new Anchor(1, 0, -.1),
                new Anchor(1, 0, 1.01), new Anchor(1, 0, Double.NaN), new Anchor(1, 0, Double.POSITIVE_INFINITY)}) {
            reject(new Anchor[]{valid[0], valid[1], bad}, twoQueries());
        }
    }

    @Test void rejectsBadCodesValuesAndKernelParameters() {
        int[] valid = {0, 1};
        for (int[] bad : new int[][]{null, {}, {0, -2}, {0, 2}}) {
            assertThrows(IllegalArgumentException.class,
                    () -> transfer(bad, 2, null, twoAnchors(), twoQueries(), 1));
        }
        assertThrows(IllegalArgumentException.class,
                () -> transfer(valid, 0, null, twoAnchors(), twoQueries(), 1));
        for (double[][] bad : new double[][][]{{{1}}, {{}, {}}, {null, {1}}, {{1}, null},
                {{1, 2}, {3}}, {{1}, {Double.NaN}}, {{Double.NEGATIVE_INFINITY}, {2}}}) {
            assertThrows(IllegalArgumentException.class,
                    () -> transfer(valid, 2, bad, twoAnchors(), twoQueries(), 1));
        }
        for (double sd : new double[]{0, -1, Double.NaN, Double.POSITIVE_INFINITY,
                                     Double.MIN_VALUE, Double.MAX_VALUE}) {
            assertThrows(IllegalArgumentException.class,
                    () -> transfer(valid, 2, null, twoAnchors(), twoQueries(), sd));
        }
    }
}
