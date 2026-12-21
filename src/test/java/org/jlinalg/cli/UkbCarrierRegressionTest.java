/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.ArrayList;
import java.util.BitSet;
import java.util.List;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.UkbCarrierRegression.*;

class UkbCarrierRegressionTest {
    private static final int[] Y = {1,3,1,8,14,4,2,2,2,10,5,0,9,8,2,3,2,2,3,3,1,1,4,4,2,5,2,0};

    private static BitSet carriers() {
        var bits = new BitSet();
        for (int i : new int[]{0,5,6,9,10,14,18,22,26}) bits.set(i);
        return bits;
    }

    private static List<Sample> data(boolean redundant) {
        var rows = new ArrayList<Sample>();
        for (int i = 0; i < Y.length; i++)
            rows.add(new Sample(i == 11 ? -0.0 : Y[i], 35 + (i*7)%17, i%2, (i*i)%11, (i*7)%13,
                    i%5, redundant ? 3*(i%5) : (i*5)%7, List.of("L1","M2","L3").get(i%3)));
        return rows;
    }

    private static void expected(Fit f, String status, int rank, double beta, double se) {
        assertEquals(status, f.status());
        assertEquals(rank, f.rank());
        assertEquals(beta, f.beta(), 1e-11);
        assertEquals(se, f.se(), 1e-11);
    }

    private static void absent(Fit f, String status, int rank) {
        assertEquals(status, f.status());
        assertEquals(rank, f.rank());
        assertTrue(Double.isNaN(f.beta()));
        assertTrue(Double.isNaN(f.se()));
    }

    // R 4.6.1 lm(y ~ age + sex + pc1 + pc2 + pc3 + pc4 + factor(batch) + carrier).
    // For the normalized cases use qnorm((rank(y) - .5) / length(y)) across all batches.
    @Test void fullModelWithTiesAndThreeSites() throws IOException {
        expected(fit(data(false), carriers(), false), "OK", 10, .75176731360980464, 1.48708590998433809);
        expected(fit(data(false), carriers(), true), "OK", 10, .53561143204669481, .41927893573547009);
    }

    @Test void redundantPrincipalComponentDoesNotConsumeResidualDegreesOfFreedom() throws IOException {
        expected(fit(data(true), carriers(), false), "OK_REDUNDANT", 9, .61679959516311178, 1.51827753787275332);
        expected(fit(data(true), carriers(), true), "OK_REDUNDANT", 9, .49451399881886043, .43144692795968498);
    }

    @Test void carrierAliasedWithSexOrSiteHasNoEstimate() throws IOException {
        var rows = data(false);
        var sex = new BitSet();
        var site = new BitSet();
        for (int i = 0; i < rows.size(); i++) {
            sex.set(i, i%2 == 1);
            site.set(i, i%3 == 1);
        }
        absent(fit(rows, sex, false), "ALIASED_CARRIER", 9);
        absent(fit(rows, site, true), "ALIASED_CARRIER", 9);
        absent(fit(rows, new BitSet(), false), "ALIASED_CARRIER", 9);
    }

    private static Sample simple(double value) {
        return new Sample(value, 42, 0, 0, 0, 0, 0, "one");
    }

    @Test void constantNuisanceAndDegenerateFits() throws IOException {
        var group = new BitSet();
        group.set(0);
        group.set(1);
        expected(fit(List.of(simple(5), simple(7), simple(1), simple(3)), group, false),
                "OK_REDUNDANT", 2, 4, Math.sqrt(2));
        absent(fit(List.of(simple(1), simple(1), simple(0), simple(0)), group, false),
                "NO_RESIDUAL_VARIANCE", 2);
        absent(fit(List.of(simple(1), simple(1), simple(1)), group, true), "NO_RESIDUAL_VARIANCE", 2);
        group.clear(1);
        absent(fit(List.of(simple(1), simple(2)), group, false), "NO_RESIDUAL_DF", 2);
        assertThrows(IOException.class, () -> fit(List.of(simple(1)), carriers(), false));
    }
}
