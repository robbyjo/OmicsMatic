/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.*;
import static org.jlinalg.genetics.GctaCojo.*;
import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;

class GctaCojoTest {
    private static final byte[] A = {2,2,2,2,0,0,0,0};
    private static final byte[] B = {2,2,2,0,2,0,0,0};
    private static final byte[] C = {2,2,0,0,2,2,0,0};

    private static Marker marker(String id, int chr, double b, double se, byte[] dose) {
        return new Marker(id,chr,1000,"A","C",.5,b,se,1,10000,.5,dose);
    }

    private static Options options(Mode mode) { return new Options(mode,10000000,5e-8,.9); }

    @Test void asymmetricPrecisionUsesTheSmallerEffectiveSampleSize() {
        var a = marker("a",1,.10,.01,A);
        var b = marker("b",1,.07,.02,B);
        double va = .5*((1-.5*.1*.1)/(.5*.01*.01)+1);
        double vb = .5*((1-.5*.07*.07)/(.5*.02*.02)+1);
        double off = .5*vb;
        double det = va*vb-off*off;
        var result = fit(List.of(a,b),1,options(Mode.JOINT),Set.of());
        assertEquals(.5,result.ld()[1][0],1e-15);
        assertEquals((vb*va*.1-off*vb*.07)/det,result.joint().get(0).beta(),1e-14);
        assertEquals((va*vb*.07-off*va*.1)/det,result.joint().get(1).beta(),1e-14);
        assertEquals(Math.sqrt(va/det),result.joint().get(1).se(),1e-14);
        var pairs = conditionalPairs(List.of(a,b),1,options(Mode.CONDITION),
                List.of(new Pair("a","b"),new Pair("b","a")));
        assertEquals(.10-off*.07/va,pairs.get(0).beta(),1e-14);
        assertEquals(.07-off*.10/vb,pairs.get(1).beta(),1e-14);
        assertEquals(Math.sqrt(1/vb),pairs.get(1).se(),1e-14);
    }

    @Test void differentChromosomesHaveZeroCovariance() {
        var result = fit(List.of(marker("a",1,.1,.01,A),marker("b",2,.2,.01,A)),1,
                options(Mode.JOINT),Set.of());
        assertEquals(0,result.ld()[0][1]);
        assertEquals(.2,result.joint().get(1).beta(),1e-15);
    }

    @Test void multivariateConditioningCanBeCollinearWithoutDuplicateVariants() {
        // A and C are independent. B correlates 0.5 with each of them.
        var inputs = List.of(marker("a",1,.1,.01,A),marker("c",1,.05,.01,C),marker("b",1,.1,.01,B));
        var config = new Options(Mode.CONDITION,500000,1e-5,.4);
        var row = fit(inputs,1,config,Set.of("a","c")).conditional().get(0);
        assertEquals("COLLINEAR",row.status());
        assertTrue(Double.isNaN(row.p()));
        assertThrows(IllegalArgumentException.class,() -> fit(inputs,1,config,Set.of("x")));
    }

    @Test void noSignificantInputDoesNotCreateALead() {
        var a = marker("a",1,.01,.01,A);
        var b = marker("b",1,.01,.01,B);
        var result = fit(List.of(a,b),1,options(Mode.SELECT),Set.of());
        assertTrue(result.joint().isEmpty());
        assertTrue(result.trace().isEmpty());
    }

    @Test void badScaleAndInvalidThresholdsFail() {
        assertThrows(IllegalArgumentException.class, ()->new Options(Mode.SELECT,1000,0,.9));
        assertThrows(IllegalArgumentException.class, ()->new Options(Mode.SELECT,1000,1e-8,1));
        var m = marker("x",1,2,.01,A);
        assertThrows(IllegalArgumentException.class, ()->fit(List.of(m),1,options(Mode.JOINT),Set.of()));
    }
}
