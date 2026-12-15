/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class GgdistEyeTest {
    @Test void matchesBoundedSkewedNumericSampleFromGgdist333() {
        var d = GgdistEye.estimate(new double[]{.1,.15,.8,2,3,5,9,12,16});
        assertEquals(2.9290238746443484,d.bandwidth(),1e-13);
        assertFalse(d.fallback());
        assertEquals(501,d.slab().size());
        assertEquals(.08739683688215394,d.slab().get(0).pdf(),1e-13);
        assertEquals(2./9,d.slab().get(2).cdf(),1e-15);
        assertEquals(.021973529744847287,d.slab().get(500).pdf(),1e-13);
        assertEquals(16,d.slab().get(500).x());
    }
    @Test void discreteMassAndBandwidthFallbackRemainVisible() {
        var point = GgdistEye.estimate(new double[]{2,2,2});
        assertEquals(3,point.slab().size());
        assertEquals(Double.POSITIVE_INFINITY,point.slab().get(1).pdf());
        assertEquals(1,point.slab().get(1).cdf());
        double[] v = new double[37];
        v[35] = 1; v[36] = 2;
        assertTrue(GgdistEye.estimate(v).fallback());
        var two = GgdistEye.estimate(new double[]{2,1});
        assertEquals(.20800467367994446,two.bandwidth(),1e-13);
        assertEquals(.95870971046026243,two.slab().get(0).pdf(),1e-12);
    }
}
