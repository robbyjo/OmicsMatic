/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.util.*;
import org.junit.jupiter.api.Test;

class VistosegSegmentationTest {
    @Test void constantColorKeepsIntensityThroughReplicatedGaussianBorder() {
        int[] rgb=new int[12];Arrays.fill(rgb,0x66994c);
        int[] enhanced=VistosegColors.enhance(new VistosegColors.RGB(3,4,rgb));
        for(int value:enhanced) assertEquals(0x80bf4c,value);
        assertEquals(0,VistosegColors.luminance(0),1e-12);
        assertEquals(100,VistosegColors.luminance(0xffffff),1e-4);
    }
    @Test void threeSeparatedColorsRepeatAndNeverUseBackgroundLabel() throws IOException {
        var rgb=new int[]{0x1122aa,0x1122aa,0x1122aa,0xffaacc,0xffaacc,0xffffff};
        var colors=new VistosegCluster(rgb);var a=colors.fit(rgb,3,27,100);var b=colors.fit(rgb,3,27,100);
        assertArrayEquals(a.labels(),b.labels());assertEquals(a.labels()[0],a.labels()[2]);
        assertNotEquals(a.labels()[0],a.labels()[3]);assertNotEquals(a.labels()[3],a.labels()[5]);
        assertEquals(6,Arrays.stream(a.counts()).sum());assertTrue(a.sse()<1e-18);
        assertThrows(IOException.class,()->colors.fit(rgb,4,27,100));
    }
    @Test void averagesAllEquallyOptimalOtsuCutBins() {
        long[] hist=new long[256];hist[60]=3;hist[180]=3;
        assertEquals(119.5/255,VistosegRefine.otsu(hist),1e-12);
    }
    @Test void appliesOtsuOnlyToSelectedOriginalPixels() throws IOException {
        var image=new VistosegColors.RGB(3,2,new int[]{0x111111,0xeeeeee,0xffffff,0x121212,0xeeeeee,0});
        var fit=VistosegRefine.refine(image,new byte[]{-1,-1,0,-1,-1,0});
        assertArrayEquals(new byte[]{-1,0,0,-1,0,0},fit.mask());
        assertEquals(4,fit.selected());assertEquals(2,fit.retained());
    }
    @Test void preservesSourceLogicalIndexOrderWhenSelectedPixelsIncludeZero() throws IOException {
        var image=new VistosegColors.RGB(2,2,new int[]{0,0x111111,0xffffff,0});
        var fit=VistosegRefine.refine(image,new byte[]{-1,-1,-1,0});
        // find(mask) is [top-left,bottom-left,top-right]; nonzeros(L) is [white,dark].
        assertArrayEquals(new byte[]{0,-1,-1,0},fit.mask());
        assertEquals(1,fit.zero());
        assertThrows(IOException.class,()->VistosegRefine.refine(image,new byte[4]));
    }
}
