/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import org.junit.jupiter.api.Test;

import static org.jlinalg.sequence.Deseq2DispersionTrend.*;
import static org.junit.jupiter.api.Assertions.*;

class Deseq2DispersionTrendTest {
    // Rows g2, g3 and g301 from deseq2_vst/control.R. Expected values from
    // DESeq2 1.52.0 estimateDispersionsGeneEst with the original size factors.
    private static final int[][] COUNTS = {{43,70,55,37,78,135,59,98},
            {1294,1229,3334,2851,5209,2855,5871,4652},{0,3,0,3,2,1,2,1}};
    private static final double[] SF = {.63536827813812413,.75865733024635984,.82702304590578402,
            .95280764797933615,1.1407853765235183,1.2119013700286301,1.4121849691225319,1.5504181844185092};

    @Test void matchesBlindAndTwoStageGridEstimates() {
        Fit r = fit(COUNTS,SF,null,Type.MEAN,0);
        assertEquals(0,r.slope());
        assertEquals(.108433323884981,r.genes().get(0).dispersion(),1e-10);
        assertEquals(.119409085819896,r.genes().get(1).dispersion(),1e-10);
        Gene grid = r.genes().get(2);
        assertEquals(.040424829741047,grid.dispersion(),1e-12);
        assertTrue(grid.grid());
        assertEquals(100,grid.iterations());
        assertThrows(UnsupportedOperationException.class,() -> r.genes().clear());
    }

    @Test void groupContrastsAndRelabeling() {
        Fit r = fit(COUNTS,SF,new int[]{1,1,1,1,2,2,2,2},Type.MEAN,0);
        assertEquals(.125906402843541,r.genes().get(0).dispersion(),1e-10);
        assertEquals(.11944694189547,r.genes().get(1).dispersion(),1e-10);
        assertEquals(r,fit(COUNTS,SF,new int[]{2,2,2,2,1,1,1,1},Type.MEAN,0));
    }

    @Test void insufficientTrendInformationRequiresExplicitAlternative() {
        assertThrows(LocalFitRequired.class,() -> fit(COUNTS,SF,null,Type.PARAMETRIC,1));
        assertThrows(IllegalArgumentException.class,() -> fit(COUNTS,SF,null,Type.MEAN,3));
        assertThrows(IllegalArgumentException.class,() -> fit(new int[2][8],SF,null,Type.MEAN,0));
    }

    @Test void invalidSamplesAndCountsAreRejectedEvenOutsideTheSubset() {
        for (int[] g : new int[][]{{1},{0,1,1,1,2,2,2,2},{1,1,1,1,3,3,3,3},{1,2,3,4,5,6,7,8}})
            assertThrows(IllegalArgumentException.class,() -> fit(COUNTS,SF,g,Type.MEAN,0));
        for (double x : new double[]{0,Double.POSITIVE_INFINITY,Double.NaN,-1}) {
            double[] sf = SF.clone();
            sf[1] = x;
            assertThrows(IllegalArgumentException.class,() -> fit(COUNTS,sf,null,Type.MEAN,0));
        }
        int[][] counts = {COUNTS[0],COUNTS[1],{0,0,0,0,0,0,0,-1}};
        assertThrows(IllegalArgumentException.class,() -> fit(counts,SF,null,Type.MEAN,1));
        assertThrows(IllegalArgumentException.class,() -> fit(COUNTS,SF,null,Type.MEAN,-1));
    }
}
