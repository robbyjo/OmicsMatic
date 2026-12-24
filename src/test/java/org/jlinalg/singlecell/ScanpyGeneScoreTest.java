/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.*;
import org.jlinalg.stats.NumpyPcg64;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.singlecell.ScanpyGeneScore.*;

class ScanpyGeneScoreTest {
    @Test void numpySpawnedChoice() {
        int[][] expected = {{6,4,17,1},{1,9,14,10},{11,18,8,13}};
        for (int i = 0; i < expected.length; i++)
            assertArrayEquals(expected[i], NumpyPcg64.child(7,i).sample(24,4));
    }

    @Test void numpyPartialShuffleBoundary() {
        // Weighted checksums of ordered Generator.choice results in NumPy 2.5.5.
        int[] sizes = {200,201,300,10001};
        long[] sums = {105856520,99843626,227903425,250734331266L};
        for (int j = 0; j < sizes.length; j++) {
            int[] x = NumpyPcg64.child(7,2).sample(10001,sizes[j]);
            long sum = 0;
            for (int i = 0; i < x.length; i++) sum += (i + 1L) * x[i];
            assertEquals(sums[j],sum);
            assertEquals(x.length,Arrays.stream(x).distinct().count());
        }
    }

    @Test void controlPolicyAndSeededStreams() {
        var means = new LinkedHashMap<String,Double>();
        means.put("target",1.0);
        for (int i = 0; i < 21; i++) means.put("g" + i,1.0);
        var g = new ScanpyGeneScore(means,null,new Options(Edition.V1130,4,4,false,true,7));
        var m = new ScanpyGeneScore(means,null,new Options(Edition.V1104,4,4,false,false,7));
        var genes = List.of("target","target");
        assertEquals(List.of("g5","g4","g15","g1"),List.copyOf(g.select(genes).controls().keySet()));
        assertEquals(List.of("g1","g5","g2","g18"),List.copyOf(m.select(genes).controls().keySet()));
        assertEquals(1,g.select(genes).targets().size());
        assertEquals(1,m.select(genes).targets().size());
    }

    @Test void minimumRanksTiedEvenRoundingAndSmallPool() {
        var means = new LinkedHashMap<String,Double>();
        means.put("a",1.0);
        means.put("b",1.0);
        means.put("c",3.0);
        means.put("d",3.0);
        means.put("e",4.0);
        var g = new ScanpyGeneScore(means,null,new Options(Edition.V1130,3,50,true,false,0));
        assertEquals(2,g.binWidth());
        var s = g.select(List.of("a","c","e"));
        assertEquals(Map.of("b",0,"d",1), s.controls());
        assertEquals(List.of(2),s.emptyBins());
        var small = new ScanpyGeneScore(means,null,new Options(Edition.V1104,25,50,true,false,0));
        assertEquals(0,small.binWidth());
        assertEquals(4,small.select(List.of("a")).controls().size());
        assertFalse(small.warnings().isEmpty());
    }

    @Test void sparseMissingAndImplicitZeros() {
        assertEquals(2,mean(4,new int[]{3,1},new double[]{6,Double.NaN}));
        assertThrows(IllegalArgumentException.class, () -> mean(4,new int[]{2,2},new double[]{1,3}));
        var selection = new Selection(List.of("a","b"),Map.of("x",0),List.of(),List.of());
        var acc = new Accumulator(selection,2);
        acc.accept("a",new int[]{1},new double[]{Double.NaN});
        acc.accept("x",new int[]{0},new double[]{1});
        assertThrows(IllegalStateException.class, () -> acc.score(0));
        acc.accept("b",new int[]{1},new double[]{2});
        assertEquals(new Score(0,1,2,1),acc.score(0));
        assertEquals(new Score(2,0,1,1),acc.score(1));
    }

    @Test void cellCycleNegativeOverrideAndTies() {
        assertEquals("S",phase(0,0));
        assertEquals("S",phase(1,1));
        assertEquals("G1",phase(-2,-1));
        assertEquals("G2M",phase(-2,0));
        assertThrows(IllegalArgumentException.class, () -> phase(0,Double.NaN));
    }

    @Test void rejectUndefinedOrUnsupportedInputs() {
        assertThrows(IllegalArgumentException.class, () -> new Options(Edition.V191,3,3,true,true,0));
        assertThrows(IllegalArgumentException.class, () -> new Options(Edition.V1130,3,3,true,true,-1));
        var g = new ScanpyGeneScore(Map.of("a",Double.NaN,"b",2.0),null,
                new Options(Edition.V1130,25,50,true,false,0));
        assertThrows(IllegalArgumentException.class, () -> g.select(List.of("a")));
        assertThrows(IllegalArgumentException.class, () -> g.select(List.of("b")));
    }
}
