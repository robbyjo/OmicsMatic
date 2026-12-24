/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import static org.junit.jupiter.api.Assertions.*;

import java.util.List;
import org.jlinalg.genetics.PlinkBedDataset.Sample;
import org.jlinalg.genetics.PlinkSexCheck.*;
import org.junit.jupiter.api.Test;

class PlinkSexCheckTest {
    private static final List<Sample> PEOPLE=List.of(new Sample("A","a",true,1),
            new Sample("B","a",true,2),new Sample("C","a",false,0),new Sample("D","a",true,0));

    @Test void p210UsesStrictLowYWithDifferentEqualityAtFemaleThreshold() {
        var a=PlinkSexCheck.reviewP210(2,.6,99);
        assertTrue(a.femaleHighF());
        assertFalse(a.lowY());
        assertEquals("NO_FLAG",PlinkSexCheck.reviewP210(1,.6,99).decision());
        assertTrue(PlinkSexCheck.reviewP210(1,Math.nextDown(.6),100).maleLowF());
        assertFalse(PlinkSexCheck.reviewP210(2,Math.nextDown(.6),99).femaleHighF());
        assertTrue(PlinkSexCheck.reviewP210(1,Math.nextUp(.6),99).lowY());
        assertFalse(PlinkSexCheck.reviewP210(1,Math.nextUp(.6),100).lowY());
        assertEquals("UNRESOLVED",PlinkSexCheck.reviewP210(1,Double.NaN,0).decision());
        assertEquals("FLAG_EXCLUSION",PlinkSexCheck.reviewP210(0,Double.NaN,0).decision());
        assertThrows(IllegalArgumentException.class,() -> PlinkSexCheck.reviewP210(3,0.,0));
    }

    @Test void rawMaleHeterozygotesStayInFButNotReference() {
        var c=new PlinkSexCheck(PEOPLE,Settings.defaults(Mode.X));
        var a=c.addX(new byte[]{(byte)(2+3*4+3*16)},null);
        assertEquals(4,a.referenceCopies());
        assertEquals(.5,a.a2Frequency());
        assertEquals(1,a.maleHeterozygotes());
        assertEquals(-1,c.result(0).f());
        assertEquals(1,c.result(2).f());
        var b=c.addX(new byte[]{(byte)(2+4+16+64)},null);
        assertEquals(0,b.referenceCopies());
        assertEquals(.5,b.frequency());
        assertEquals(2,c.result(0).heterozygotes());
        assertEquals(1,c.result(1).calledX());
        assertEquals(.5,c.result(1).expectedHeterozygotes());
        assertFalse(c.result(2).concordant());
    }

    @Test void referenceCountingAndPseudocountsDoNotRecodeRawGenotypes() {
        var c=new PlinkSexCheck(PEOPLE,new Settings(Mode.X,.2,.8,0,0,true,true,true));
        var a=c.addX(new byte[]{(byte)(3+2*16)},null);
        assertEquals(7,a.referenceCopies());
        assertEquals(3./9,a.a2Frequency());
        assertEquals(a.a2Frequency(),a.frequency());
        assertEquals(1,c.result(2).heterozygotes());
        var f=new PlinkSexCheck(PEOPLE,Settings.defaults(Mode.X));
        var b=f.addX(new byte[]{(byte)(3+2*16)},null);
        assertEquals(5,b.referenceCopies());
        assertEquals(.2,b.a2Frequency());
        assertEquals(.8,b.frequency());
    }

    @Test void frequencyLimitsDoNotSilentlyRestoreMonomorphicOrMissingCalls() {
        var c=new PlinkSexCheck(PEOPLE,Settings.defaults(Mode.X));
        assertEquals(Decision.ALL_MISSING,c.addX(new byte[]{85},.2).decision());
        assertEquals(Decision.FREQUENCY_LIMIT,c.addX(new byte[]{0},null).decision());
        assertEquals(Decision.FREQUENCY_LIMIT,c.addX(new byte[]{0},1e-10).decision());
        assertThrows(IllegalArgumentException.class,c::validate);
        assertEquals(Decision.USED,c.addX(new byte[]{0},1e-8).decision());
        assertEquals(1,c.xSites());
        assertEquals(1,c.result(0).f());
        assertThrows(IllegalArgumentException.class,() -> c.addX(new byte[]{0},Double.NaN));
        assertThrows(IllegalArgumentException.class,() -> c.addX(new byte[0],null));
        assertThrows(IllegalStateException.class,() -> c.addY(new byte[]{0}));
    }

    @Test void thresholdsAndMissingCallsUseOriginalDecisionOrder() {
        var x=new Settings(Mode.YCOUNT,.4,.4,2,1,false,false,false);
        assertEquals(0,x.classify(.4,1));
        assertEquals(2,x.classify(Math.nextDown(.4),2));
        assertEquals(0,x.classify(.1,3));
        assertEquals(1,x.classify(.5,1));
        assertEquals(0,x.classify(.5,0));
        assertEquals(0,x.classify(Double.NaN,3));
        var y=new PlinkSexCheck(PEOPLE,Settings.defaults(Mode.Y_ONLY));
        assertThrows(IllegalArgumentException.class,y::validate);
        assertEquals(3,y.addY(new byte[]{(byte)(4+32)}));
        assertEquals(1,y.result(2).yCalls());
        assertEquals(1,y.result(2).inferred());
        assertTrue(Double.isNaN(y.result(0).f()));
        assertThrows(IllegalArgumentException.class,()->new Settings(Mode.Y_ONLY,.2,.8,1,1,false,false,false));
        assertThrows(IllegalArgumentException.class,()->new Settings(Mode.X,.8,.2,0,0,false,false,false));
    }
}
