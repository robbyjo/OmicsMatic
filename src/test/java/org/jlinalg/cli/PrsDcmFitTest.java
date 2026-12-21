/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

final class PrsDcmFitTest {
    @Test void coefficientsAndFinalInformationMatchR() throws IOException {
        // R 4.6.1 glm(y ~ a + b, family=binomial(), control=glm.control(epsilon=1e-13)).
        // SE from sqrt(diag(solve(crossprod(X * sqrt(mu*(1-mu)))))) at fitted mu.
        double[][] x = new double[99][3];
        double[] y = new double[x.length];
        for (int i = 0; i < x.length; i++) {
            int a = i % 11 - 5, b = i / 11 - 4;
            x[i] = new double[]{1, a, b};
            y[i] = (i * 37 + 13) % 101 < 35 + 2*a - 4*b ? 1 : 0;
        }
        var fit = PrsDcmFit.fit(x, y);
        assertArrayEquals(new double[]{-0.67445740176228031, 0.04180276851562001, -0.15183313866725476},
                fit.beta(), 1e-10);
        assertArrayEquals(new double[]{0.21742779461210882, 0.06833636628294103, 0.0850171447799544},
                fit.se(), 1e-10);
        assertEquals(0.43140068083593236, fit.fitted()[0], 1e-10);
        assertEquals(0.45582666319857928, fit.fitted()[17], 1e-10);
        assertEquals(0.25487550266253062, fit.fitted()[98], 1e-10);
    }

    @Test void rescalingRestoresOriginalUnitsAndLeavesInputUntouched() throws IOException {
        double[][] x = new double[18][3];
        double[] y = new double[x.length];
        // Each group has six people, with one, three and four cases respectively.
        for (int i = 0; i < x.length; i++) {
            int g = i / 6;
            x[i] = new double[]{1, g == 1 ? 1e-120 : 0, g == 2 ? 1e120 : 0};
            y[i] = i % 6 < (g == 0 ? 1 : g == 1 ? 3 : 4) ? 1 : 0;
        }
        var fit = PrsDcmFit.fit(x, y);
        assertEquals(-Math.log(5), fit.beta()[0], 1e-10);
        assertEquals(Math.log(5), fit.beta()[1] * 1e-120, 1e-10);
        assertEquals(Math.log(10), fit.beta()[2] * 1e120, 1e-10);
        assertEquals(Math.sqrt(1.2), fit.se()[0], 1e-10);
        assertEquals(Math.sqrt(1.2 + 2.0/3), fit.se()[1] * 1e-120, 1e-10);
        assertEquals(Math.sqrt(1.2 + 0.75), fit.se()[2] * 1e120, 1e-10);
        assertEquals(1.0/6, fit.fitted()[0], 1e-10);
        assertEquals(0.5, fit.fitted()[6], 1e-10);
        assertEquals(2.0/3, fit.fitted()[12], 1e-10);
        assertEquals(1e-120, x[6][1]);
        assertEquals(1e120, x[12][2]);
    }

    @Test void constantFittedProbabilitiesAreValidWithOverlap() throws IOException {
        var fit = PrsDcmFit.fit(new double[][]{{1,0},{1,0},{1,1},{1,1}}, new double[]{1,0,1,0});
        assertArrayEquals(new double[]{0.5,0.5,0.5,0.5}, fit.fitted(), 1e-12);
        assertEquals(Math.sqrt(2), fit.se()[0], 1e-10);
        assertEquals(2, fit.se()[1], 1e-10);
    }

    @Test void rejectsCompleteAndQuasiCompleteSeparation() {
        double[] y = {0,0,0,1,1,1};
        double[][] x = {{1,-3},{1,-2},{1,-1},{1,1},{1,2},{1,3}};
        assertThrows(IOException.class, () -> PrsDcmFit.fit(x, y));
        x[2][1] = x[3][1] = 0;
        assertThrows(IOException.class, () -> PrsDcmFit.fit(x, y));
    }

    @Test void requiresFullRank() {
        double[][] x = {{1,0,0},{1,1,2},{1,2,4},{1,3,6},{1,4,8}};
        double[] y = {0,1,0,1,0};
        assertThrows(IOException.class, () -> PrsDcmFit.fit(x, y));
        for (var row : x) row[2] = 0;
        assertThrows(IOException.class, () -> PrsDcmFit.fit(x, y));
    }

    @Test void requiresFiniteDesignInterceptAndBinaryVariation() {
        double[][] x = {{1,0},{1,0},{1,1},{1,1}};
        for (double v : new double[]{0,1}) {
            assertThrows(IOException.class, () -> PrsDcmFit.fit(x, new double[]{v,v,v,v}));
        }
        for (double v : new double[]{-1,0.1,Double.NaN}) {
            assertThrows(IOException.class, () -> PrsDcmFit.fit(x, new double[]{v,1,0,1}));
        }
        x[0][0] = 0;
        assertThrows(IOException.class, () -> PrsDcmFit.fit(x, new double[]{0,1,0,1}));
        x[0][0] = 1;
        x[3][1] = Double.POSITIVE_INFINITY;
        assertThrows(IOException.class, () -> PrsDcmFit.fit(x, new double[]{0,1,0,1}));
    }
}
