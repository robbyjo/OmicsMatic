/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.WebGestalt.*;

class WebGestaltTest {
    @Test void firstAbsoluteExtremumBreaksOppositeSignTie() {
        var genes = List.of(new Gene("A",3),new Gene("B",2),new Gene("C",1),
                            new Gene("D",-1),new Gene("E",-2));
        var walk = observed(genes,weights(genes),new Term("set",new int[]{0,3,4}));
        assertEquals(new Walk(.5,1,"A"),walk);
    }

    @Test void zeroIsCountedInBothMeansButOnlyOneNominalTail() {
        double[] draws = {-1,-.5,0,.25,.75};
        var pool = new Pool(5);
        Scale up = normalize(.75,draws,pool), down = normalize(-.5,draws,new Pool(5));
        assertEquals(1.0/3,up.p());
        assertEquals(1,down.p());
        assertEquals(.75/(1/(3+1e-6)+1e-6),up.nes());
        assertEquals(-.5/(1.5/(3-1e-6)+1e-6),down.nes());
    }

    @Test void emptySideIsExplicitAndZeroUsesTheNegativeNull() {
        var pool = new Pool(3);
        assertEquals(new Scale(0,0,0,0),normalize(.9,new double[]{-.2,-.8,-.7},pool));
        var observations = new Pool(1);
        observations.add(0);
        observations.sort();
        pool.sort();
        assertEquals(1,pool.fdr(0,observations));
    }

    @Test void pooledFdrIncludesEqualityAndCapsAtOne() {
        var pool = new Pool(6);
        var ranked = new Pool(4);
        for (double x : new double[]{-2,-1,-.5,.5,1,1}) pool.add(x);
        for (double x : new double[]{-2,-1,.5,1}) ranked.add(x);
        pool.sort();
        ranked.sort();
        assertEquals(2.0/3,pool.fdr(-2,ranked));
        assertEquals(1,pool.fdr(1,ranked));
        assertEquals(2.0/3,pool.fdr(-1,ranked));
    }

    @Test void sharedShuffleKeepsIdenticalSetsIdenticalAndIsRepeatable() throws IOException {
        var genes = List.of(new Gene("A",4),new Gene("B",3),new Gene("C",2),
                            new Gene("D",-1),new Gene("E",-3));
        var sets = List.of(new Term("X",new int[]{0,1,3}),new Term("Y",new int[]{0,1,3}));
        var w = weights(genes);
        var obs = sets.stream().map(t -> observed(genes,w,t)).toArray(Walk[]::new);
        var orders = new ArrayList<String>();
        Result[] a = fit(w,sets,obs,80,9,order -> {
            assertArrayEquals(new int[]{0,1,2,3,4},Arrays.stream(order).sorted().toArray());
            orders.add(Arrays.toString(order));
        },new ArrayList<>());
        assertEquals(80,orders.size());
        assertTrue(new HashSet<>(orders).size() > 1);
        assertEquals(a[0],a[1]);
        assertArrayEquals(a,fit(w,sets,obs,80,9,null,new ArrayList<>()));
    }
}
