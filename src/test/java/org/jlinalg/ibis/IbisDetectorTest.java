/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.ibis;

import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class IbisDetectorTest {
    private static final IbisDetector.Threshold LOW=new IbisDetector.Threshold(1,0,.02f);

    private static IbisDetector.Chromosome build(byte[] pairCalls) {
        var c=new IbisDetector.Chromosome("22",2,pairCalls.length);
        for(int i=0;i<pairCalls.length;i++)c.add(i,i+100,i*.02f,100000,new byte[]{pairCalls[i]});
        return c;
    }
    private static List<IbisDetector.Call> run(byte[] calls,IbisDetector.Threshold one,
                IbisDetector.Threshold two,IbisDetector.Threshold hbd) throws Exception {
        var segments=new ArrayList<IbisDetector.Call>();
        IbisDetector.detect(build(calls),new IbisDetector.Options(one,two,hbd),segments::add);
        return segments;
    }
    @Test void pendingErrorsRequireLaterCleanWindowAndMissingCountsUseUnion() throws Exception {
        byte[] input=new byte[256];input[70]=12;input[71]=5;input[195]=12;
        var results=run(input,LOW,null,null);
        assertEquals(1,results.size());
        var s=results.get(0);assertEquals(100,s.firstBp());assertEquals(291,s.lastBp());
        assertEquals(191,s.markers());assertEquals(1,s.errors());
        input[72]=12;
        results=run(input,LOW,null,null);
        assertEquals(2,results.size());assertEquals(163,results.get(0).lastBp());assertEquals(228,results.get(1).firstBp());
    }
    @Test void ibd2PartitionsEnvelopeAndLeavesSourceSentinel() throws Exception {
        byte[] input=new byte[256];
        Arrays.fill(input,0,64,(byte)8);Arrays.fill(input,192,256,(byte)8);
        var out=run(input,LOW,LOW,null);
        assertEquals(List.of("IBD1","IBD2","IBD1"),out.stream().map(IbisDetector.Call::type).toList());
        assertEquals(-1,out.get(0).errors());
        assertEquals(out.get(1).firstBp(),out.get(0).lastBp());
        assertEquals(out.get(1).lastBp(),out.get(2).firstBp());
    }
    @Test void hbdCountsUnusedBitsInPartialWindowAsHeterozygous() throws Exception {
        var out=run(new byte[194],LOW,null,LOW);
        assertEquals(3,out.size());
        assertEquals(293,out.get(0).lastBp());
        assertEquals("HBD",out.get(1).type());assertEquals(291,out.get(1).lastBp());
        assertEquals(-1,out.get(2).person2());
    }
    @Test void markerMinimumInclusiveAndCentimorganMinimumStrict() throws Exception {
        byte[] calls=new byte[128];float cm=127*.02f;
        assertTrue(run(calls,new IbisDetector.Threshold(128,cm,0),null,null).isEmpty());
        assertEquals(1,run(calls,new IbisDetector.Threshold(128,Math.nextDown(cm),0),null,null).size());
        assertTrue(run(calls,new IbisDetector.Threshold(129,0,0),null,null).isEmpty());
    }
}
