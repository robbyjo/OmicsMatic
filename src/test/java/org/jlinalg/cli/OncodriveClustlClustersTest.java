/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.List;
import org.junit.jupiter.api.Test;
import static org.jlinalg.cli.OncodriveClustlClusters.*;
import static org.junit.jupiter.api.Assertions.*;

class OncodriveClustlClustersTest {
    private static Cluster only(List<Cluster> clusters) {
        assertEquals(1, clusters.size());
        return clusters.get(0);
    }

    private static void check(Cluster cluster, int left, int peak, int right, double score, int... members) {
        assertEquals(left, cluster.left());
        assertEquals(peak, cluster.peak());
        assertEquals(right, cluster.right());
        assertArrayEquals(members, cluster.members());
        assertEquals(score, cluster.score(), 1e-11);
    }

    @Test void recurrentSiteRetainsEveryObservation() {
        var cluster = only(find(81, new int[]{40, 40, 40, 40}));
        check(cluster, 40, 40, 40, 400, 0, 1, 2, 3);
    }

    @Test void clipsEdgesAndExcludesAllFlatProfiles() {
        var clusters = find(40, new int[]{39, 0, 39, 0});
        assertEquals(2, clusters.size());
        check(clusters.get(0), 0, 0, 0, 100, 1, 3);
        check(clusters.get(1), 39, 39, 39, 100, 0, 2);
        assertTrue(find(2, new int[]{0, 1}).isEmpty());
        assertTrue(find(1, new int[]{0, 0}).isEmpty());
    }

    @Test void adjacentEqualMaximaFavorTheLeftAndTrimToTheMutations() {
        var cluster = only(find(30, new int[]{13, 12}));
        check(cluster, 12, 12, 13, 100 + 100 / Math.sqrt(2), 0, 1);
    }

    @Test void separatedEqualPeaksReturnInDeferredOrder() {
        var clusters = find(60, new int[]{26, 11, 11, 26});
        assertEquals(2, clusters.size());
        check(clusters.get(0), 26, 26, 26, 100, 0, 3);
        check(clusters.get(1), 11, 11, 11, 100, 1, 2);
    }

    @Test void mergeIncludesElevenBasesFromTheRightMarginButNotTwelve() {
        // A peak at 13 has its first zero at 19. The next peak can be as far away as 30.
        var joined = only(find(60, new int[]{30, 13, 30, 13, 13}));
        check(joined, 13, 13, 30, 300 + 200 / Math.pow(Math.sqrt(2), 17), 0, 1, 2, 3, 4);
        var separate = find(60, new int[]{31, 13, 31, 13, 13});
        assertEquals(2, separate.size());
        check(separate.get(0), 13, 13, 13, 180, 1, 3, 4);
        check(separate.get(1), 31, 31, 31, 80, 0, 2);
    }

    @Test void repeatMergingToConvergenceAndSupportAStrongerRightPeak() {
        var chained = only(find(72, new int[]{27, 10, 44, 10, 27, 27, 44, 10, 10}));
        double expected = 400 + 300 / Math.pow(Math.sqrt(2), 17) + 200 / Math.pow(2, 17);
        check(chained, 10, 10, 44, expected, 0, 1, 2, 3, 4, 5, 6, 7, 8);
        var strongerRight = only(find(60, new int[]{10, 27, 27}));
        check(strongerRight, 10, 27, 27, 200 + 100 / Math.pow(Math.sqrt(2), 17), 0, 1, 2);
    }

    @Test void isolatedRowsCountTowardTheDenominatorButFailTheClusterCutoff() {
        assertTrue(find(100, new int[]{}).isEmpty());
        assertTrue(find(100, new int[]{4}).isEmpty());
        assertTrue(find(100, new int[]{2, 60}).isEmpty());
        var cluster = only(find(100, new int[]{14, 75, 12}));
        check(cluster, 12, 13, 14, 2 * (200.0 / 3) / Math.sqrt(2), 0, 2);
    }

    @Test void onlyBoundaryExonsContributeToCrossExonScoreDistances() {
        int[] mutations = {14, 25, 14, 14};
        var adjacent = only(find(40, mutations, new int[]{0, 15}));
        check(adjacent, 14, 14, 25, 300 + 100 / Math.pow(Math.sqrt(2), 11), 0, 1, 2, 3);
        var acrossThree = only(find(40, mutations, new int[]{0, 15, 25}));
        check(acrossThree, 14, 14, 25, 300 + 100 / Math.sqrt(2), 0, 1, 2, 3);
    }

    @Test void sparseLongElementPreservesOffsetsAndMemberOrderWithoutSortingTheInput() {
        int[] offsets = {900_000_000, 8, 900_000_000, 10, 8, 8};
        int[] original = offsets.clone();
        var clusters = find(1_000_000_000, offsets);
        assertArrayEquals(original, offsets);
        assertEquals(2, clusters.size());
        check(clusters.get(0), 8, 8, 10, 4 * (50 + 100.0 / 12), 1, 3, 4, 5);
        check(clusters.get(1), 900_000_000, 900_000_000, 900_000_000, 200.0 / 3, 0, 2);
    }

    @Test void rejectInvalidOffsetsAndAmbiguousExonStartsBeforeFiltering() {
        assertThrows(IllegalArgumentException.class, () -> find(0, new int[0]));
        assertThrows(IllegalArgumentException.class, () -> find(3, new int[]{-1}));
        assertThrows(IllegalArgumentException.class, () -> find(3, new int[]{0, 3}));
        for (int[] starts : List.of(new int[0], new int[]{1}, new int[]{0, 3, 3}, new int[]{0, 4, 2}, new int[]{0, 5}))
            assertThrows(IllegalArgumentException.class, () -> find(5, new int[]{1, 2}, starts));
    }
}
