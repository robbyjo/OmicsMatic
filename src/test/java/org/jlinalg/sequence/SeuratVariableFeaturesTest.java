/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.io.IOException;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class SeuratVariableFeaturesTest {
    private static SeuratVariableFeatures.Result example(SeuratVariableFeatures.Trend trend) throws IOException {
        // A, B and C have one positive count each. D has one zero, E is constant.
        return SeuratVariableFeatures.fit(5, new int[]{0,4,5,6,6}, new int[]{0,1,2,3,3,3},
                new double[]{4,8,4,4,4,4}, 3, 1, 1.5, trend);
    }

    @Test void clippingIsOneSidedAndImplicitZerosCount() throws IOException {
        var fit = example((m,v,span) -> {
            assertArrayEquals(new double[]{1,2,1,3}, m);
            assertArrayEquals(new double[]{4,16,4,4}, v);
            assertEquals(1, span);
            return new double[]{1,1,1,1};
        });
        assertEquals(4, fit.nonconstant());
        assertEquals(5, fit.recomputed());
        assertEquals(-1, fit.singularFits());
        var rows = fit.features();
        assertEquals(1.75, rows.get(0).standardized());
        assertEquals(4.75, rows.get(1).standardized());
        assertEquals(1.75, rows.get(2).standardized());
        assertEquals(4, rows.get(3).standardized());
        assertEquals(0, rows.get(4).standardized());
        assertArrayEquals(new int[]{3,1,0,2,0}, rows.stream().mapToInt(r -> r.rank()).toArray());
    }

    @Test void nativeFitRecoversQuadraticLogTrend() {
        int n = 80;
        int[] index = new int[n];
        double[] value = new double[n];
        for (int i = 0; i < n; i++) value[i] = (index[i] = i) + 1;
        var fit = SeuratVariableFeatures.fit(n, new int[]{0,n,n,n,n}, index, value, 20, 0.4, 2);
        assertEquals(0, fit.singularFits());
        assertEquals(20, fit.features().stream().filter(x -> x.rank() > 0).count());
        for (var row : fit.features()) {
            assertEquals(4 * row.mean() * row.mean(), row.variance());
            assertEquals(row.variance(), row.expected(), 1e-9);
            assertEquals(1, row.standardized(), 1e-11);
        }
    }

    @Test void rejectsSparseAndModelErrors() {
        assertThrows(IllegalArgumentException.class, () -> SeuratVariableFeatures.fit(
                5, new int[]{0,2,2}, new int[]{0,0}, new double[]{1,2}, 2, 1, 1));
        assertThrows(IllegalArgumentException.class, () -> SeuratVariableFeatures.fit(
                5, new int[]{0,1,1}, new int[]{0}, new double[]{-1}, 2, 1, 1));
        assertThrows(IllegalArgumentException.class, () -> SeuratVariableFeatures.fit(
                5, new int[]{0,0,0}, new int[0], new double[0], 2, 1, 1));
        assertThrows(IOException.class, () -> example((m,v,s) -> new double[3]));
        assertThrows(IllegalArgumentException.class, () -> example((m,v,s) -> new double[]{1,Double.NaN,1,1}));
        assertThrows(IllegalArgumentException.class, () -> example((m,v,s) -> new double[]{1,0,1,1}));
    }
}
