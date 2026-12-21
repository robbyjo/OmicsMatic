/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import org.junit.jupiter.api.Test;
import org.jlinalg.stats.FisherTables;
import static org.junit.jupiter.api.Assertions.*;

class PlinkFisherTest {
    @Test void agreesWithIntegerEnumerationIncludingZeroCells() {
        for (int a=0;a<6;a++) for (int b=0;b<6;b++) for (int c=0;c<6;c++) for (int d=0;d<6;d++) {
            var result = PlinkFisher.test(a,b,c,d);
            double exact = a+b==0 || c+d==0 || a+c==0 || b+d==0 ? 1 :
                    FisherTables.test(new int[][]{{a,b},{c,d}},FisherTables.DEFAULT_WORK).probability();
            assertEquals(exact,result.p(),2e-15);
            assertEquals(Math.log(exact),result.logP(),3e-15);
        }
    }

    @Test void publishedAndSubnormalTails() {
        double p = PlinkFisher.test(25,384,838,13).p();
        assertEquals(4.777874969864532e-272,p,1e-284);
        for (int n : new int[]{250,510,535,1024,4096}) {
            double expected = Math.log(2);
            for (int j=1;j<=n;j++) expected -= Math.log((n+j)/(double)j);
            var r = PlinkFisher.test(0,n,n,0);
            assertEquals(expected,r.logP(),1e-9);
            assertEquals(Math.exp(expected),r.p(),Math.max(1e-10*r.p(),Double.MIN_VALUE));
            assertEquals(r,PlinkFisher.test(n,0,0,n));
        }
    }

    @Test void rejectInvalidCounts() {
        assertThrows(IllegalArgumentException.class, () -> PlinkFisher.test(0,1,2,-1));
        assertThrows(IllegalArgumentException.class, () -> PlinkFisher.test(1,0,0,Integer.MAX_VALUE));
    }
}
