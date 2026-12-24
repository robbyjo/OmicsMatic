/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.*;
import org.jlinalg.xwas.LdscLiability;
import org.jlinalg.genetics.MultivariateLdsc.Trait;
import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;

class MultivariateLdscTest {
    private static Trait trait(int n, String label) {
        var t = new Trait(label, new double[n], new double[n], new byte[n], LdscLiability.quantitative());
        Arrays.fill(t.n(), 1000);
        Arrays.fill(t.sign(), (byte)1);
        for (int k = 0; k < n; k++) t.z()[k] = Math.sqrt(.1 + .02 * (k % 9));
        return t;
    }
    private static double[] scores(int n) {
        double[] l = new double[n];
        for (int k = 0; k < n; k++) l[k] = k % 9 - .5;
        return l;
    }

    @Test void exactSequenceIncludesLastMarkerAndRetainsRawSubunitScores() {
        int n = 403;
        var traits = List.of(trait(n,"A"), trait(n,"B"));
        var f = MultivariateLdsc.fit(scores(n), scores(n), 1000, traits, 200, false, true);
        var del = f.pairs().get(1).blocks();
        assertEquals(200, del[100].first());
        assertEquals(402, del[199].last());
        assertEquals(403, Arrays.stream(del).mapToInt(MultivariateLdsc.Block::count).sum());
        assertEquals(.02, f.s()[0][1], 1e-12);
        assertEquals(.11, f.intercept()[0][1], 1e-12);
        assertEquals(1, f.standardizedS()[0][1], 1e-12);
    }

    @Test void markerIntersectionCanBeMadeIdenticalAcrossAllModels() {
        int n = 97;
        var traits = List.of(trait(n,"A"), trait(n,"B"), trait(n,"C"));
        traits.get(1).sign()[0] = 0;
        traits.get(2).sign()[10] = 0;
        var f = MultivariateLdsc.fit(scores(n), scores(n), 1000, traits, 5, false, false);
        assertEquals(List.of(97,96,96,96,95,96),f.pairs().stream().map(MultivariateLdsc.Pair::count).toList());
        assertEquals(95, f.commonSnps());
        var g = MultivariateLdsc.fit(scores(n), scores(n), 1000, traits, 5, true, false);
        for (var p : g.pairs()) {
            assertEquals(95, p.count());
            assertEquals(1, p.blocks()[0].first());
            assertEquals(g.pairs().get(0).blocks()[0].last(), p.blocks()[0].last());
        }
    }

    @Test void varyingSampleSizesUseGeometricMeanOfPairMeans() {
        int n = 30;
        var a = trait(n, "A");
        var b = trait(n, "B");
        a.sign()[0] = 0;
        for (int k = 0; k < n; k++) {
            a.n()[k] = 100 + k;
            b.n()[k] = 200 - k;
        }
        var f = MultivariateLdsc.fit(scores(n), scores(n), 1000, List.of(a,b), 5, false, false);
        assertEquals(Math.sqrt(115 * 185), f.pairs().get(1).meanN(), 1e-12);
        assertEquals(185.5, f.pairs().get(2).meanN(), 1e-12);
    }

    @Test void matchesBlockOverrideAndRejectsSingularDeleteFit() {
        assertEquals(31, MultivariateLdsc.blockCount(18,31));
        assertEquals(211, MultivariateLdsc.blockCount(19,31));
        double[] ld = {1,1,1,1,1,2};
        assertThrows(IllegalArgumentException.class, () ->
                MultivariateLdsc.fit(ld,ld,1000,List.of(trait(6,"A"),trait(6,"B")),2,false,false));
    }
}
