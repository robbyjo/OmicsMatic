/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.loess;

import static org.junit.jupiter.api.Assertions.*;

import java.util.Arrays;
import org.junit.jupiter.api.Test;

class LoessInterpolationTest {
    // R 4.6.1 stats::loess(y ~ x, span=span)$fitted, default cell 0.2.
    // i = 1:n, y = sin(i/3) + cos(i/6), x = log10((i * stride) %% period + 1).
    private static LoessInterpolation.Result fit(int n, int stride, int period, double span) {
        double[] x = new double[n], y = new double[n];
        for (int i = 1; i <= n; i++) {
            x[i - 1] = Math.log10(i * stride % period + 1);
            y[i - 1] = Math.sin(i / 3.0) + Math.cos(i / 6.0);
        }
        return LoessInterpolation.fit(x, y, span);
    }

    @Test void defaultVstSpanUsesTheSameSplitsThroughTiedPredictors() {
        double[] first = {
            0.079096569240771894, 0.22991762682448807, 0.27304959461317296,
            0.46289782970001808, 0.33118485397711528, 0.076274775379683649,
            0.22043958145152626, 0.040137600255149182, 0.12617518163206912,
            0.050191196998999321, -0.2102643601699902, -0.2507999236588293,
            -0.18852082826242053, 0.012110494490987583, -0.17397389118153,
            0.29345755435036114, 0.12726622710378899, -0.086790822990489819,
            -0.15434678702586149, -0.55376302711462788, -0.44324282720643932
        };
        var result = fit(38, 13, 21, 0.3);
        assertEquals(0, result.singularFits());
        double[] fitted = result.fitted();
        assertEquals(38, fitted.length);
        for (int i = 0; i < fitted.length; i++) assertEquals(first[i % 21], fitted[i], 2e-12);
        Arrays.fill(fitted, Double.NaN);
        assertEquals(first[0], result.fitted()[0], 2e-12);
    }

    @Test void interpolatesBetweenLocalQuadraticsInOriginalOrder() {
        assertArrayEquals(new double[]{
            0.33924156455914856, -0.036349708547688535, 0.64073787488272227,
            0.50771944935856061, -0.048922947833564934, 0.50488829338658248,
            0.53561777932722388, -0.096658067540312212, 0.38234312561438655,
            0.17078101611334498, -0.13819610450072792, 0.2838395997403681,
            -0.31023703000531005, -0.36917828551937809, 0.19292493686427514,
            -0.86165907530596475, -0.51590167737777981, 0.10975460685789594,
            -1.5422813559200179
        }, fit(19, 7, 22, 0.75).fitted(), 2e-12);
    }

    @Test void pseudoinverseAtRepeatedValuesReportsAllSingularVertices() {
        var result = fit(40, 1, 4, 0.3);
        double[] values = {0.061257666616633122, 0.079814044150984989,
                0.094293707513307151, 0.10288571121784763};
        double[] fitted = result.fitted();
        assertEquals(6, result.singularFits());
        for (int i = 0; i < fitted.length; i++) assertEquals(values[i % 4], fitted[i], 2e-12);
    }

    @Test void spansAboveOneExpandTheBandwidth() {
        var result = fit(80, 31, 77, 1.2);
        assertEquals(0, result.singularFits());
        double[] fitted = result.fitted();
        assertEquals(0.11837335095535988, fitted[0], 2e-12);
        assertEquals(0.12571473717956136, fitted[37], 2e-12);
        assertEquals(1.2268054456204549, fitted[76], 2e-12);
    }

    @Test void manyDuplicateRowsCannotAddRankToQuadratic() {
        int n = 12000;
        double[] x = new double[n], y = new double[n];
        // Every vertex has at most two positive-weight predictor values.
        // At each observed knot the pseudoinverse gives the group mean.
        for (int i = 0; i < n; i++) {
            x[i] = Math.log10(1 + i % 6);
            y[i] = i % 6 + ((i / 6) % 2 == 0 ? -0.125 : 0.125);
        }
        var result = LoessInterpolation.fit(x, y, 0.4);
        assertEquals(8, result.singularFits());
        var fitted = result.fitted();
        for (int i = 0; i < n; i++) assertEquals(i % 6, fitted[i], 1e-10);
    }

    @Test void rejectsInvalidOrUndefinedFits() {
        double[] x = {1, 2, 3, 4, 5}, flat = {1, 1, 1, 1, 1};
        assertThrows(IllegalArgumentException.class, () -> LoessInterpolation.fit(x, new double[4], 1));
        assertThrows(IllegalArgumentException.class, () -> LoessInterpolation.fit(flat, x, 1));
        assertThrows(IllegalArgumentException.class, () -> LoessInterpolation.fit(x, x, .3));
        assertThrows(IllegalArgumentException.class, () -> LoessInterpolation.fit(x, x, Double.NaN));
        assertThrows(IllegalArgumentException.class, () -> LoessInterpolation.fit(x, x, 0));
        assertThrows(IllegalArgumentException.class, () -> LoessInterpolation.fit(
                new double[]{1, 1, 1, 1, 2}, x, .6));
        x[3] = Double.POSITIVE_INFINITY;
        assertThrows(IllegalArgumentException.class, () -> LoessInterpolation.fit(x, flat, 1));
        assertThrows(IllegalArgumentException.class, () -> LoessInterpolation.fit(flat, x, 1));
    }
}
