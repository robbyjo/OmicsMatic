/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.util.*;
import java.io.IOException;
import org.junit.jupiter.api.Test;
import static org.jlinalg.sequence.SeuratVariableFeatures.*;
import static org.junit.jupiter.api.Assertions.*;

class SeuratVstVersionTest {
    private static final Trend ONE = (mu, var, span) -> {
        var out = new double[var.length];
        Arrays.fill(out, 1);
        return out;
    };

    @Test void directUsesEveryRowAndClipsOnlyUpperResiduals() throws Exception {
        var result = fit(4, new int[]{0,2,2,4}, new int[]{0,2,1,2}, new double[]{9,3,6,3},
                2, 1, 1, ONE, Profile.SEURAT_5_1_0);
        assertEquals(new Feature(3,27,1,9.5,1), result.features().get(0));
        assertEquals(new Feature(2,12,1,4.5,2), result.features().get(1));
        assertEquals(new Feature(2,3,1,3,0), result.features().get(2));
        assertEquals(new Feature(0,0,0,0,0), result.features().get(3));
        assertEquals(0, result.recomputed());
        assertEquals(3, result.nonconstant());
    }

    @Test void earlyVersionDividesBeforeSquaringFarFromCutoff() throws IOException {
        int n = 850, cells = 8;
        int[] offsets = new int[cells+1], rows = new int[n];
        double[] values = new double[n];
        Arrays.fill(offsets,1,cells+1,n);
        for (int i=0; i<n; i++) {
            rows[i] = i;
            values[i] = 1+i;
        }
        Trend trend = (mu, variance, span) -> {
            double[] v = new double[n];
            Arrays.fill(v, 7.25);
            return v;
        };
        var old = fit(n, offsets, rows, values, 10, .3, 2, trend, Profile.SEURAT_5_1_0);
        var now = fit(n, offsets, rows, values, 10, .3, 2, trend, Profile.SEURAT_5_6_0);
        assertEquals(now, fit(n, offsets, rows, values, 10, .3, 2, trend));
        assertEquals(110, now.recomputed());
        int differences = 0;
        for (int i=0; i<n; i++) {
            double mean = values[i]/cells;
            double hit = Math.min(2,(values[i]-mean)/Math.sqrt(7.25));
            double zero = mean/Math.sqrt(7.25);
            var f = old.features().get(i);
            assertEquals((hit*hit + zero*zero*7)/7, f.standardized());
            if (f.standardized() != now.features().get(i).standardized()) differences++;
        }
        assertTrue(differences > 0);
    }

    @Test void tiedRowsKeepInputOrder() throws Exception {
        var r = fit(3,new int[]{0,3,3},new int[]{0,1,2},new double[]{4,4,4},
                2,1,1,ONE,Profile.SEURAT_5_1_0);
        assertEquals(List.of(1,2,0),r.features().stream().map(Feature::rank).toList());
    }

    @Test void invalidFittedValuesAreRejectedForBothProfiles() {
        for (Profile profile : Profile.values())
            assertThrows(IllegalArgumentException.class, () ->
                    fit(3,new int[]{0,3,3},new int[]{0,1,2},new double[]{3,4,5},
                            1,1,2,(x,y,s) -> new double[]{1,Double.NaN,1},profile));
    }
}
