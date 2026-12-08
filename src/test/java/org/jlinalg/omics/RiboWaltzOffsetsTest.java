/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.omics;

import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.omics.RiboWaltzOffsets.*;

class RiboWaltzOffsetsTest {
    static void add(NavigableMap<Integer,LengthGroup> samples,int len,int anchor,int distance,int n,boolean start) {
        for (int i=0;i<n;i++) {
            int five=anchor+distance;
            var r=new Read("s","t",five,five+len-1,len,100,405);
            samples.computeIfAbsent(len,k->new LengthGroup()).observe(r,start,6);
        }
    }
    @Test void consensusPassesInformationAcrossLengthsAndFallsBackOutsideAnchor() {
        NavigableMap<Integer,LengthGroup> groups=new TreeMap<>();
        for (int len:new int[]{27,28}) {
            add(groups,len,100,-13,1,true);
            add(groups,len,100,-12,len==27?6:5,true);
            add(groups,len,100,-11,1,true);
        }
        add(groups,30,100,7,1,true);
        var result=RiboWaltzOffsets.estimate(groups,"auto");
        assertEquals("5end",result.end());assertEquals(12,result.distance());
        var first=result.offsets().get(0);
        assertEquals(12,first.tentative5());assertEquals(14,first.tentative3());
        var last=result.offsets().get(2);
        assertFalse(last.aroundSite());assertNull(last.tentative5());assertEquals(17,last.corrected3());
        assertEquals(6.25,last.totalPercentage());
    }

    @Test void forcedEndAndStopMinusFiveUseTheirOwnAnchor() {
        NavigableMap<Integer,LengthGroup> groups=new TreeMap<>();
        add(groups,28,400,-13,1,false);add(groups,28,400,-12,5,false);add(groups,28,400,-11,1,false);
        var result=RiboWaltzOffsets.estimate(groups,"3end");
        assertEquals(15,result.distance());assertEquals(12,result.offsets().get(0).corrected5());
    }

    @Test void temporaryPeakRequiresBothNeighborsAndConsensusTiesAreExplicit() {
        NavigableMap<Integer,LengthGroup> groups=new TreeMap<>();
        add(groups,27,100,-12,4,true);
        assertThrows(IllegalArgumentException.class,()->RiboWaltzOffsets.estimate(groups,"auto"));
        add(groups,27,100,-13,1,true);add(groups,27,100,-11,1,true);
        add(groups,28,100,-12,1,true);add(groups,28,100,-11,4,true);add(groups,28,100,-10,1,true);
        assertThrows(IllegalArgumentException.class,()->RiboWaltzOffsets.estimate(groups,"auto"));
    }

    @Test void lengthFilterUsesIndependentEndpointDenominatorsAndInclusiveCutoff() {
        var g=new LengthGroup();
        for(int five:new int[]{99,100,101,109}) {
            g.observe(new Read("s","tx",five,five+3,4,100,110),true,6);
        }
        assertEquals(2,g.frame5(0));assertEquals(1,g.frame5(1));
        assertEquals(1,g.frame3(0));assertEquals(1,g.frame3(1));assertEquals(1,g.frame3(2));
        assertTrue(g.periodic(100.0/3-1e-10));assertFalse(g.periodic(50));
    }
}
