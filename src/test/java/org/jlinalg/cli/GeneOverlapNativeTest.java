package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;

class GeneOverlapNativeTest {
    private static GeneOverlapNative.Result compare(List<String> a, List<String> b, int genome) {
        return GeneOverlapNative.test(GeneOverlapNative.prepare(a), GeneOverlapNative.prepare(b), genome);
    }

    private static GeneOverlapNative.Result table(int neither, int onlyA, int onlyB, int both) {
        List<String> a = new ArrayList<>();
        List<String> b = new ArrayList<>();
        for (int i = 0; i < both; i++) { a.add("C"+i); b.add("C"+i); }
        for (int i = 0; i < onlyA; i++) a.add("A"+i);
        for (int i = 0; i < onlyB; i++) b.add("B"+i);
        return compare(a, b, neither + onlyA + onlyB + both);
    }

    @Test void characterSetsPreserveOrderCaseAndLiteralMissingLookingStrings() {
        var a = Arrays.asList("B",null,"a","","NA","B","X","Ω");
        var b = Arrays.asList("Ω","X","Z","a","NA",null,"");
        var r = compare(a,b,74);
        assertEquals(List.of("a","","NA","X","Ω"),r.intersection());
        assertEquals(List.of("B","a","","NA","X","Ω","Z"),r.union());
        assertEquals(6,r.sizeA()); assertEquals(6,r.sizeB());
        assertEquals(5.0/7,r.jaccard());
        assertEquals(210.73982137682947,r.oddsRatio(),1e-9);
        assertEquals(2.2078178928752357e-6,r.pValue(),1e-18);
    }

    @Test void greaterTailAndConditionalRatherThanSampleOddsMatchR() {
        var r = table(415,76,62,35);
        assertArrayEquals(new int[]{415,76,62,35},new int[]{r.neither(),r.onlyA(),r.onlyB(),r.both()});
        assertEquals(3.0752294956612576,r.oddsRatio(),1e-11);
        assertEquals(7.6378879166126665e-6,r.pValue(),1e-18);
        assertEquals(35.0/173.0,r.jaccard());
    }

    @Test void allMissingAndEmptyComparisonRetainsSourceBoundary() {
        for (int genome : new int[]{0,23000}) {
            var r = compare(Arrays.asList(null,null),null,genome);
            assertTrue(r.union().isEmpty()); assertTrue(r.intersection().isEmpty());
            assertEquals(genome,r.neither()); assertEquals(0,r.oddsRatio());
            assertEquals(1,r.pValue()); assertEquals(0,r.jaccard());
        }
    }

    @Test void supportEndpointsTakePriorityWhenMarginsAreFixed() {
        var outside = compare(List.of("a"),List.of("b"),3);
        assertEquals(0,outside.oddsRatio()); assertEquals(1,outside.pValue());
        var enriched = compare(List.of("a"),List.of("a"),4);
        assertEquals(Double.POSITIVE_INFINITY,enriched.oddsRatio()); assertEquals(.25,enriched.pValue(),1e-15);
        var wholeGenome = compare(List.of("a"),List.of("a"),1);
        assertEquals(0,wholeGenome.oddsRatio()); assertEquals(1,wholeGenome.pValue());
    }

    @Test void backgroundValidationUsesTheDistinctUnion() {
        assertEquals(2,compare(List.of("a","a"),List.of("b"),2).union().size());
        assertThrows(IllegalArgumentException.class,() -> compare(List.of("a","b"),List.of("c","b"),2));
        assertThrows(IllegalArgumentException.class,() -> compare(null,null,-1));
    }

    @Test void sourceToleranceAndProbabilityUnderflowAreRetained() {
        var r = table(50000,20,20,2000);
        assertEquals(0,r.pValue());
        assertEquals(1.0/Math.ulp(1.0),r.oddsRatio());
    }

    @Test void smallSupportDoesNotAllocateTheGenome() {
        var r = table(2147483500,17,11,3);
        assertEquals(10426.181963431452,r.oddsRatio(),1e-7);
        assertEquals(2.514015383475289e-22,r.pValue(),1e-34);
    }
}
