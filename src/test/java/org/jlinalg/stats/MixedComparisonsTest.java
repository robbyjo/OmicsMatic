/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.util.List;
import org.junit.jupiter.api.Test;
import org.jlinalg.stats.MixedComparisons.Difference;
import static org.junit.jupiter.api.Assertions.*;

class MixedComparisonsTest {
    @Test void welchRetainsEachGroupsSamplingVariance() {
        var d=MixedComparisons.welch(5,30,5,9,12,27);
        assertEquals(18,d.estimate());
        assertEquals(2,d.se());
        assertEquals(16/(.25+9./8),d.df(),1e-12);
        assertThrows(IllegalArgumentException.class,()->MixedComparisons.welch(1,30,5,9,12,27));
        assertThrows(IllegalArgumentException.class,()->MixedComparisons.welch(6,1,0,7,2,0));
    }
    @Test void multipleMethodsReduceToStudentForTwoMeans() {
        var d=new Difference(2,0.5,7.5);
        for (String method : new String[]{"tukey","holm","holm-sidak","bonferroni","sidak","none"}) {
            var r=MixedComparisons.adjust(List.of(d),2,method,.05).get(0);
            assertEquals(d.p(),r.adjusted(),1e-12);
            assertEquals(4,r.upper()+r.lower(),1e-12);
        }
    }
    @Test void stepDownPreservesOrderAndTies() {
        var a=new Difference(-2,1,8);
        var b=new Difference(7,1,4);
        var v=List.of(a,b,a);
        var h=MixedComparisons.adjust(v,3,"holm",.05);
        assertEquals(h.get(0),h.get(2));
        assertEquals(3*b.p(),h.get(1).adjusted(),1e-12);
        assertEquals(Math.max(2*a.p(),3*b.p()),h.get(0).adjusted(),1e-12);
        assertThrows(IllegalArgumentException.class,()->MixedComparisons.adjust(v,4,"tukey",.05));
    }
}
