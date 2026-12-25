/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import static org.junit.jupiter.api.Assertions.*;
import java.util.List;
import java.util.concurrent.CancellationException;
import org.junit.jupiter.api.Test;

class PrsCsPosteriorTest {
    private static final List<double[][]> BLOCKS=List.of(new double[][]{{1,.15},{.15,1}},new double[][]{{1}});
    private static final double[] BETA={.007,-.01,.03};

    private static PrsCsPosterior.Settings settings(double a,double b,Double phi) {
        return new PrsCsPosterior.Settings(20000,a,b,phi,16,4,3,105);
    }

    // getian107/PRScs fbc9ec0 mcmc_gtb.mcmc, beta_std/write_psi/write_pst TRUE.
    // Retained iterations 6, 9, 12, 15. Means are accumulated before unit conversion.
    @Test void matchesOriginalNonAlignedBurninAndAutomaticPhi() {
        var s=settings(1,.5,null);
        var fit=PrsCsPosterior.fit(BLOCKS,BETA,s,true);
        assertEquals(4,fit.retained());
        assertArrayEquals(new double[]{-4.423479e-4,1.272050e-4,6.908712e-4,2.730137e-3},fit.draws()[0],5.1e-10);
        assertArrayEquals(new double[]{-.005244973,-.009274509,-.005736941,-.008617584},fit.draws()[1],5.1e-10);
        assertArrayEquals(new double[]{.01007518,.01174680,.007632556,.01214227},fit.draws()[2],5.1e-9);
        assertArrayEquals(new double[]{.06573395,.4855011,.9428628},fit.psi(),5.1e-8);
        assertEquals(.125,fit.meanPhi(),.00051);
        var meanOnly=PrsCsPosterior.fit(BLOCKS,BETA,s,false);
        assertNull(meanOnly.draws());
        assertArrayEquals(fit.mean(),meanOnly.mean());
        assertArrayEquals(fit.psi(),meanOnly.psi());
        for (int j=0;j<3;j++) assertEquals(java.util.Arrays.stream(fit.draws()[j]).average().orElseThrow(),
                fit.mean()[j],1e-17);
    }

    @Test void preservesFixedPhiAndNegativeGigOrder() {
        var fit=PrsCsPosterior.fit(BLOCKS,BETA,settings(.3,.7,.0001),true);
        assertEquals(.0001,fit.meanPhi(),1e-18);
        assertArrayEquals(new double[]{-.001677863,.00004259466,-.00002178735,-.000001352303},
                fit.draws()[0],5.1e-10);
        assertArrayEquals(new double[]{.004539522,.02184943,.7300121},fit.psi(),5.1e-8);
    }

    @Test void singularValueAdjustmentIsNotDiagonalNormalization() {
        double[] corrected=PrsCsPosterior.project(new double[][]{{1,1.2},{1.2,1}});
        assertArrayEquals(new double[]{1.1,1.1,1.1,1.1},corrected,2e-14);
    }

    @Test void rejectsMalformedChainsAndSupportsCancellation() {
        var s=settings(1,.5,null);
        assertThrows(IllegalArgumentException.class,()->settings(.1,.2,0.));
        assertThrows(IllegalArgumentException.class,()->settings(.1,Double.POSITIVE_INFINITY,null));
        assertThrows(IllegalArgumentException.class,()->PrsCsPosterior.fit(BLOCKS,new double[]{.1,.2},s,true));
        assertThrows(ArithmeticException.class,()->PrsCsPosterior.project(new double[][]{{Double.NaN}}));
        assertThrows(IllegalArgumentException.class,()->PrsCsPosterior.project(new double[][]{{1,2}}));
        assertThrows(CancellationException.class,()->PrsCsPosterior.fit(BLOCKS,BETA,s,true,
                ()->{throw new CancellationException();}));
    }
}
