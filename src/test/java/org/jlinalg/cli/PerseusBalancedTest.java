/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class PerseusBalancedTest {
    @Test void twoTriplicatesVisitAllMixedAssignmentsWithTheirMultiplicity() {
        int[][] groups={{0,1,2},{3,4,5}};
        var paths=PerseusBalanced.all(groups);
        Map<String,Integer> frequencies=new HashMap<>();
        paths.forEach(groups,false,g -> {
            int[] first=g[0].clone();
            Arrays.sort(first);
            assertTrue(first[0]<3 && first[2]>=3);
            frequencies.merge(Arrays.toString(first),1,Integer::sum);
        });
        assertEquals(72,paths.repetitions());
        assertEquals(18,frequencies.size());
        assertEquals(Set.of(4),new HashSet<>(frequencies.values()));
        assertArrayEquals(new int[][]{{0,1,2},{3,4,5}},groups);
    }

    @Test void eachOfThreeTriplicatesContributesOneSampleToEveryGroup() {
        int[][] groups={{0,1,2},{3,4,5},{6,7,8}};
        Set<String> orders=new HashSet<>();
        var plan=PerseusBalanced.all(groups);
        plan.forEach(groups,true,allocation -> {
            assertTrue(orders.add(Arrays.deepToString(allocation)));
            for (var part:allocation)
                assertEquals(3,Arrays.stream(part).map(i->i/3).distinct().count());
        });
        assertEquals(1296,orders.size());
    }

    @Test void unevenGroupsMatchAnIndependentSlotSchedule() {
        int[][] groups={{6,2},{1,3,9},{0,7,4,5}};
        var paths=PerseusBalanced.all(groups);
        Set<String> allocations=new HashSet<>();
        paths.forEach(groups,true,g -> {
            // Slots 0,1,2,0,1,2,1,2,2 skip each destination once full.
            int[] samples={g[0][0],g[1][0],g[2][0],g[0][1],g[1][1],g[2][1],g[1][2],g[2][2],g[2][3]};
            int[] copy=samples.clone();
            Arrays.sort(copy);
            assertArrayEquals(new int[]{0,1,2,3,4,5,6,7,9},copy);
            int changes=0;
            for (int i=1;i<samples.length;i++) if (group(samples[i-1])!=group(samples[i])) changes++;
            assertEquals(2,changes);
            assertTrue(allocations.add(Arrays.toString(samples)));
        });
        assertEquals(1728,allocations.size());
    }

    private static int group(int i) {
        return switch(i) { case 6,2 -> 0; case 1,3,9 -> 1; default -> 2; };
    }

    @Test void limitsCheckedBeforeStartingTheFactorialLoop() {
        var ok=PerseusBalanced.all(new int[][]{new int[7],new int[3]});
        assertEquals(60480,ok.repetitions());
        assertDoesNotThrow(()->ok.check(1653));
        assertThrows(IllegalArgumentException.class,()->ok.check(1654));
        assertThrows(IllegalArgumentException.class,()->PerseusBalanced.all(new int[][]{new int[128],new int[2]}));
        assertThrows(IllegalArgumentException.class,()->PerseusBalanced.all(new int[100][2]));
    }

    @Test void integralTailCountsPreserveOldSeededPermutationsAndAllTheirTies() {
        int[][] groups={{0,1,2},{3,4,5}};
        double[][] rows={{0,1,2,3,4,5},{5,6,7,1,2,3},{2,2,2,2,2,2},{0,1,2,3,4,5}};
        for (boolean anova:new boolean[]{false,true}) {
            var plan=PerseusBalanced.sampled(107,13);
            var stream=new PerseusStatistics.Draws(13);
            var i=new int[1];
            plan.forEach(groups,anova,g->{
                var draw=anova ? new PerseusStatistics.Draws(13+i[0]) : stream;
                assertArrayEquals(draw.balance(groups),g);
                i[0]++;
            });
            assertEquals(107,i[0]);
            var result=PerseusStatistics.permutation(rows,groups,anova,0.1,PerseusBalanced.all(groups));
            var table=result.thresholds();
            assertEquals(3,table.length);
            assertEquals(4*72,table[2].nullCount());
            assertEquals(4,table[2].observed());
            assertEquals(1.0,table[2].q());
            assertEquals(result.q()[0],result.q()[3]);
        }
    }
}
