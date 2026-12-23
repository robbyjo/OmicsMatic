/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.List;
import org.junit.jupiter.api.Test;

class RegenieNonAdditiveTest extends RegenieDosageFixture {
    @Test void useOrientedPosteriorMassAndMeanAfterRecoding() throws Exception {
        for (String test : List.of("dominant", "recessive")) {
            Path out = run(0, false, false, "--test", test);
            var r = record(out, "inheritance", "fraction");
            assertEquals("A", r.get("ALLELE1"));
            assertEquals("NO", r.get("ALLELE1_IS_MINOR"));
            assertEquals("15", r.get("N_OBSERVED"));
            double sum = test.equals("dominant") ? 8 * .8 + 4 : 8 * .4 + 2;
            assertEquals(sum, Double.parseDouble(r.get("MODEL_SUM")), 1e-13);
            assertEquals(sum / 15, Double.parseDouble(r.get("MODEL_MEAN")), 1e-13);
            assertEquals(5.2, Double.parseDouble(r.get("HOM_ALLELE1")), 1e-13);
            assertEquals(.52, Double.parseDouble(record(out, "results", "fraction").get("A1FREQ")), 1e-13);
            assertEquals(test.equals("dominant") ? "DOM" : "REC", record(out, "results", "fraction").get("TEST"));
            assertEquals("NA", record(out, "inheritance", "empty").get("MODEL_MEAN"));
            assertEquals("NA", record(out, "inheritance", "empty").get("ALLELE1_IS_MINOR"));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Missing 8-bit BGEN"));
        }
    }

    @Test void inclusiveThresholdAndExclusionPrecedence() throws Exception {
        Path a = run(0, true, false, "--test", "recessive", "--min-homs", "5.2");
        assertEquals("REC", record(a, "results", "fraction").get("TEST"));
        Path b = run(0, true, false, "--test", "recessive", "--min-homs", "5.20001", "--min-mac", "1");
        assertEquals("LOW_HOMS", record(b, "excluded", "fraction").get("REASON"));
        assertEquals("LOW_MAC", record(b, "excluded", "border").get("REASON"));
        assertEquals("MONOMORPHIC", record(b, "excluded", "fixed").get("REASON"));
        assertEquals("NO_CALLS", record(b, "excluded", "empty").get("REASON"));
        Path c = run(0, true, false, "--test", "recessive", "--min-info", "0");
        assertEquals("LOW_INFO", record(c, "excluded", "uncertain").get("REASON"));
        assertEquals("LOW_MODEL_MEAN", record(c, "excluded", "border").get("REASON"));
    }

    @Test void majorAlleleIsNeverSilentlyFlippedForBinaryTests() throws Exception {
        Path a = run(0, true, true, "--test", "recessive", "--require-minor", "true");
        assertEquals("ALLELE1_MAJOR", record(a, "excluded", "fraction").get("REASON"));
        Path b = run(0, true, true, "--test", "recessive", "--allele-order", "last", "--require-minor", "true");
        var r = record(b, "inheritance", "fraction");
        assertEquals("YES", r.get("ALLELE1_IS_MINOR"));
        assertEquals("AT", record(b, "results", "fraction").get("ALLELE1"));
        assertEquals(8 * .2 + 3, Double.parseDouble(r.get("MODEL_SUM")), 1e-13);
    }

    @Test void xUsesAlleleCountsForMinorStatusAndWarnsAboutHemizygosity() throws Exception {
        write("X");
        Path out = run(0, true, false, "--genome-build", "b38", "--test", "dominant");
        assertEquals("YES", record(out, "inheritance", "fraction").get("ALLELE1_IS_MINOR"));
        assertEquals("22", record(out, "x-variants", "fraction").get("AN"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("hemizygous"));
        run(2, true, false, "--genome-build", "b38", "--test", "dominant", "--skip-dosage-comp", "true");
    }

    @Test void invalidOptionsAndNoAdmissionsPublishNoTestTables() throws Exception {
        for (String min : List.of("-1", "NaN", "Infinity", "9999")) {
            Path out = run(2, true, false, "--test", "recessive", "--min-homs", min);
            assertFalse(Files.exists(out.resolve("inheritance.tsv")));
        }
        run(2, false, false, "--test", "dominant", "--min-homs", "2");
        run(2, false, false, "--test", "heterozygote");
        run(2, false, true, "--require-minor", "true");
        run(2, false, false, "--test", "recessive", "--require-minor", "maybe");
        bgen = dir.resolve("missing.bgen");
        run(3, true, true, "--test", "recessive");
    }

    @Test void bedRetainsAnExactTieAndCountsOnlyObservedHomozygotes() throws Exception {
        bgen = dir.resolve("tie");
        Files.writeString(dir.resolve("tie.bim"), "1 tie 0 101 A G\n1 miss 0 102 C T\n");
        StringBuilder fam = new StringBuilder();
        for (int i = 0; i < 16; i++) fam.append("F i").append(i).append(" 0 0 2 -9\n");
        Files.writeString(dir.resolve("tie.fam"), fam);
        // First allele is the reference. 0xE0 would have two reference calls, a het and a tested hom.
        Files.write(dir.resolve("tie.bed"), new byte[] {108, 27, 1, (byte) 0xf0, (byte) 0xf0,
                (byte) 0xf0, (byte) 0xf0, (byte) 0xe1, (byte) 0xe0, (byte) 0xe0, (byte) 0xe0});
        Path out = run(0, false, false, "--format", "bed", "--test", "recessive", "--require-minor", "true",
                "--min-homs", "4");
        assertEquals("YES", record(out, "inheritance", "tie").get("ALLELE1_IS_MINOR"));
        assertEquals("REC", record(out, "results", "tie").get("TEST"));
        assertEquals("15", record(out, "results", "miss").get("N"));
        assertEquals(4., Double.parseDouble(record(out, "inheritance", "miss").get("MODEL_SUM")));
        assertFalse(Files.exists(out.resolve("dosages.tsv")));
    }

    @Test void explicitAdditivePreservesOriginalTables() throws Exception {
        Path a = run(0, false, false);
        Path b = run(0, false, false, "--test", "additive");
        for (String t : List.of("results.tsv", "excluded.tsv", "dosages.tsv"))
            assertEquals(-1L, Files.mismatch(a.resolve(t), b.resolve(t)));
        assertFalse(Files.exists(b.resolve("inheritance.tsv")));
    }
}
