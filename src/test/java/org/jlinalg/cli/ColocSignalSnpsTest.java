/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import static org.jlinalg.cli.ColocSignalSnps.*;
import static org.junit.jupiter.api.Assertions.*;

class ColocSignalSnpsTest {
    @Test void ranksAllRowsAndIncludesEveryExactBoundaryTieInInputOrder() {
        Snp first = new Snp("rs1", .5), z = new Snp("rsZ", .1875), a = new Snp("rsA", .1875);
        Snp tail = new Snp("rs2", .125);
        var input = List.of(z, tail, first, a);
        var expected = List.of(new Ranked(first, 1, .5, true), new Ranked(z, 2, .6875, true),
                new Ranked(a, 3, .875, true), new Ranked(tail, 4, 1, false));
        assertEquals(expected, rank(input, .6875));
        assertEquals(expected, rank(input, .65));
        assertEquals(List.of(z, tail, first, a), input);
    }

    @Test void p170CoverageUsesConditionalMassAndStopsAtTheFirstCrossing() {
        var input = List.of(new Snp("rs1", .60), new Snp("rs2", .35), new Snp("rs3", .05));
        var rows = rank(input, .95);
        assertEquals(List.of(true, true, false), rows.stream().map(Ranked::included).toList());
        assertEquals(.95, rows.get(1).cumulative());
        assertTrue(rank(input, Math.nextUp(.95)).get(2).included());
    }

    @Test void adjacentProbabilitiesAreNotTiedAndBothSignedZerosKeepTheirOrder() {
        var input = List.of(new Snp("lead", .5), new Snp("neg", -0.0),
                new Snp("lower", Math.nextDown(.25)), new Snp("other", .25), new Snp("pos", 0.0));
        var rows = rank(input, .75);
        assertEquals(List.of("lead", "other", "lower", "neg", "pos"),
                rows.stream().map(r -> r.snp().id()).toList());
        assertEquals(List.of(true, true, false, false, false), rows.stream().map(Ranked::included).toList());
    }

    @Test void compensationRetainsIndividuallySubUlpContributions() {
        var input = new ArrayList<Snp>();
        input.add(new Snp("lead", 1.0 - Math.scalb(1.0, -52)));
        for (int i = 0; i < 8; i++) input.add(new Snp("tail" + i, Math.scalb(1.0, -55)));
        var rows = rank(input, Math.nextDown(1.0));
        assertEquals(Math.nextDown(1.0), rows.get(4).cumulative());
        assertEquals(1.0, rows.get(8).cumulative());
        assertTrue(rows.stream().allMatch(Ranked::included));
    }

    @Test void rejectsInvalidOrDuplicateSnpIds() {
        for (String id : Arrays.asList(null, "", " ", " rs", "r s", "r\ts", "rs\n", "r\u0085s", "r\u00A0s", "null"))
            assertThrows(IllegalArgumentException.class, () -> rank(List.of(new Snp(id, 1)), .95));
        assertThrows(IllegalArgumentException.class, () -> rank(Arrays.asList((Snp)null), .95));
        assertThrows(IllegalArgumentException.class, () -> rank(List.of(new Snp("rs", .8), new Snp("rs", .2)), .95));
    }

    @Test void rejectsBadCoverageAndInvalidOrUndefinedMass() {
        for (double v : new double[]{-1, 0, 1, 1.1, Double.NaN, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class, () -> rank(List.of(new Snp("rs", 1)), v));
        for (double v : new double[]{-1, 0, .9, 1.1, Double.NaN, Double.NEGATIVE_INFINITY, Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class, () -> rank(List.of(new Snp("rs", v)), .95));
        assertThrows(IllegalArgumentException.class, () -> rank(null, .95));
        assertThrows(IllegalArgumentException.class, () -> rank(List.of(), .95));
    }

    @Test void neverRenormalizesSmallMassErrorsOrClaimsUnattainableCoverage() {
        var one = new Snp("rs", 1 - 5e-9);
        assertEquals(List.of(new Ranked(one, 1, one.posterior(), true)), rank(List.of(one), .95));
        assertThrows(IllegalArgumentException.class, () -> rank(List.of(one), 1 - 1e-9));
    }
}
