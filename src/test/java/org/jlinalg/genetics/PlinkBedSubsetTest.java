/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import static org.junit.jupiter.api.Assertions.*;
import java.util.*;
import org.jlinalg.genetics.PlinkBedSubset.*;
import org.junit.jupiter.api.Test;

class PlinkBedSubsetTest {
    @Test void preservesEveryCallAndPaddingAcrossAllSevenSampleMasks() {
        byte[] original = {(byte)0xe4,0x1b};
        for (int mask=1; mask<128; mask++) {
            int[] selected = new int[Integer.bitCount(mask)];
            int n=0;
            for (int i=0; i<7; i++) if ((mask & (1 << i))!=0) selected[n++] = i;
            byte[] result = new Projection(7,selected).apply(original);
            assertEquals((n+3)/4,result.length);
            int[] calls = {0,1,2,3,3,2,1};
            for (int i=0; i<4*result.length; i++)
                assertEquals(i<n ? calls[selected[i]] : 0,(result[i/4] >>> (2*(i%4))) & 3);
        }
        assertArrayEquals(new byte[]{(byte)0xe4,0x1b},original);
    }

    @Test void sampleOrderAndPaddingAreValidated() {
        for (int[] bad : new int[][]{{},{1,0},{1,1},{-1},{4},{0,2,2}})
            assertThrows(IllegalArgumentException.class,()->new Projection(4,bad));
        var subset = new Projection(5,new int[]{2,4});
        assertThrows(IllegalArgumentException.class,()->subset.apply(new byte[]{0}));
        assertThrows(IllegalArgumentException.class,()->subset.apply(new byte[]{0,4}));
    }

    @Test void reusedProjectionCannotRelabelSamples() {
        int[] ids={0,2,5};
        var subset = new Projection(6,ids);
        ids[2]=1;
        assertArrayEquals(new byte[]{0x38},subset.apply(new byte[]{(byte)0xe4,12}));
        assertArrayEquals(new byte[]{0},subset.apply(new byte[]{0,0}));
    }

    @Test void nestedAndTouchingRangesCountBothEnds() {
        var index = new Intervals(List.of(new Range(6,7,9),new Range(6,2,7),new Range(6,3,4),
                new Range(1,10,11),new Range(6,12,12),new Range(6,2,3)));
        for (int i=1;i<=13;i++)
            assertEquals((i>=2 && i<=9) || i==12,index.contains(6,i));
        assertFalse(index.contains(5,7));
        assertTrue(index.contains(1,11));
        assertThrows(IllegalArgumentException.class,()->new Range(6,0,12));
        assertThrows(IllegalArgumentException.class,()->new Range(6,15,12));
        assertThrows(IllegalArgumentException.class,()->new Range(23,1,12));
    }
}
