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
            var mid = PlinkFisher.test(0,n,n,0,true);
            assertEquals(expected - Math.log(2),mid.logP(),1e-9);
            assertEquals(Math.exp(expected - Math.log(2)),mid.p(),Math.max(1e-10*mid.p(),Double.MIN_VALUE));
            assertEquals(mid,PlinkFisher.test(n,0,0,n,true));
        }
    }

    @Test void midPAtModesAndDegenerateMargins() {
        assertEquals(0.5,PlinkFisher.test(0,0,3,7,true).p());
        assertEquals(0.5,PlinkFisher.test(0,0,0,0,true).p());
        assertEquals(2.0/3,PlinkFisher.test(1,1,1,1,true).p(),1e-15);
        assertEquals(11.0/20,PlinkFisher.test(1,2,2,1,true).p(),1e-15);
        assertEquals(1.0/20,PlinkFisher.test(0,3,3,0,true).p(),1e-15);
    }

    private static long choose(int n, int k) {
        long value = 1;
        for (int i=1;i<=k;i++) value = value*(n-i+1)/i;
        return value;
    }

    @Test void midPAgreesWithFixedMarginIntegerEnumeration() {
        for (int a=0;a<6;a++) for (int b=0;b<6;b++) for (int c=0;c<6;c++) for (int d=0;d<6;d++) {
            int first = a+b, second = c+d, column = a+c;
            long observed = choose(first,a)*choose(second,c);
            long doubledTail = 0;
            for (int i=Math.max(0,column-second);i<=Math.min(first,column);i++) {
                long ways = choose(first,i)*choose(second,column-i);
                if (ways <= observed) doubledTail += ways == observed ? ways : 2*ways;
            }
            double expected = doubledTail / (2.0*choose(first+second,column));
            var result = PlinkFisher.test(a,b,c,d,true);
            assertEquals(expected,result.p(),2e-15);
            assertEquals(Math.log(expected),result.logP(),3e-15);
            assertEquals(PlinkFisher.test(a,b,c,d),PlinkFisher.test(a,b,c,d,false));
        }
    }

    @Test void rejectInvalidCounts() {
        assertThrows(IllegalArgumentException.class, () -> PlinkFisher.test(-1,1,2,0,true));
        assertThrows(IllegalArgumentException.class, () -> PlinkFisher.test(0,0,Integer.MAX_VALUE,1,true));
        assertThrows(IllegalArgumentException.class, () -> PlinkFisher.test(0,1,2,-1));
        assertThrows(IllegalArgumentException.class, () -> PlinkFisher.test(1,0,0,Integer.MAX_VALUE));
    }
}
