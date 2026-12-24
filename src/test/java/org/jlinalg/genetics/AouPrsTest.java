/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import org.junit.jupiter.api.Test;
import static org.jlinalg.genetics.AouPrs.Mode.*;
import static org.junit.jupiter.api.Assertions.*;

class AouPrsTest {
    @Test void biallelicCallsAgreeForEitherAlleleAndPhase() {
        for (var mode:AouPrs.Mode.values())
            for (int first=0;first<2;first++)
                for (int second=0;second<2;second++) {
                    assertEquals(first+second,AouPrs.dose(mode,1,first,second));
                    assertEquals(2-first-second,AouPrs.dose(mode,0,first,second));
                    assertEquals(0,AouPrs.dose(mode,-1,first,second));
                }
    }

    @Test void categoryAndLocalCountsAreDistinct() {
        for (var mode:AouPrs.Mode.values()) {
            var scores=new AouPrs(mode,1);
            scores.add(0,0,-1,1,2);
            scores.add(0,1,3,2,2);
            scores.add(0,1,1,2,0);
            scores.add(0,0,2,-1,-1);
            scores.add(0,-1,2,-1,-1);
            assertEquals(mode==MT ? 6 : mode==VDS_GT ? 10 : 4,scores.sum(0));
            assertEquals(mode==VDS_LOCAL ? 0 : 3,scores.categoryDifferences());
            assertEquals(2,scores.missingCalls());
            assertEquals(mode==MT ? 4 : 5,scores.count(0));
        }
    }

    @Test void retainFullPrecisionAndDefinedZerosUntilExport() {
        var scores=new AouPrs(MT,2);
        scores.add(0,1,1.23456,0,1);
        scores.add(0,1,-1.23454,1,0);
        scores.add(0,1,0.0,1,1);
        scores.add(1,0,-0.1,-1,-1);
        assertEquals(2e-5,scores.sum(0),1e-15);
        assertEquals(3,scores.count(0));
        assertEquals(0,scores.count(1));
        assertEquals(0,scores.sum(1));
    }

    @Test void rejectInvalidCallsAndOverflow() {
        var scores=new AouPrs(MT,1);
        assertThrows(IllegalArgumentException.class,()->scores.add(0,0,1,0,-1));
        assertThrows(IllegalArgumentException.class,()->scores.add(0,1,Double.NaN,1,1));
        assertThrows(ArithmeticException.class,()->scores.add(0,0,Double.MAX_VALUE,0,0));
        assertEquals(0,scores.count(0));
    }
}
