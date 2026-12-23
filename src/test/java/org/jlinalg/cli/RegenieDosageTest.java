/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;

class RegenieDosageTest extends RegenieDosageFixture {
    @Test void unroundedDiploidCountsAndPosteriorVarianceBeforeImputation() throws Exception {
        Path out = run(0, false, false);
        var r = record(out, "dosages", "fraction");
        assertEquals("1", r.get("CHROM"));
        assertEquals("15", r.get("N_OBSERVED"));
        assertEquals("30", r.get("AN"));
        // Eight uncertain dosages with mean 1.2 and variance 0.56, seven hard calls.
        assertEquals(8 * .56, Double.parseDouble(r.get("POSTERIOR_VARIANCE_SUM")), 1e-13);
        double sum = 8 * 1.2 + 6;
        double f = sum / 30;
        assertEquals(sum, Double.parseDouble(r.get("AC")), 1e-13);
        assertEquals(f, Double.parseDouble(r.get("A1FREQ")), 1e-13);
        assertEquals(1 - 8 * .56 / (30 * f * (1 - f)), Double.parseDouble(r.get("INFO")), 1e-13);
        assertEquals("15", record(out, "results", "fraction").get("N"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Mean-imputed 1"));
        assertFalse(Files.exists(out.resolve("x-variants.tsv")));
    }

    @Test void signedInfoRetainedInAuditAndOptionalFilter() throws Exception {
        Path out = run(0, true, false);
        assertTrue(Double.parseDouble(record(out, "dosages", "uncertain").get("INFO")) < 0);
        assertEquals("NA", record(out, "results", "uncertain").get("INFO"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NEGATIVE INFO"));
        Path filtered = run(0, true, false, "--min-info", "0");
        var row = record(filtered, "excluded", "uncertain");
        assertEquals("LOW_INFO", row.get("REASON"));
        assertEquals(record(out, "dosages", "uncertain").get("INFO"), row.get("INFO"));
        assertEquals("1.0", record(run(0, true, false, "--min-info", "1"), "results", "certain").get("INFO"));
    }

    @Test void missingFixedAndFractionalMac() throws Exception {
        var out = run(0, true, false, "--min-mac", "0.81");
        assertEquals("NO_CALLS", record(out, "excluded", "empty").get("REASON"));
        assertEquals("NA", record(out, "excluded", "empty").get("INFO"));
        assertEquals("MONOMORPHIC", record(out, "excluded", "fixed").get("REASON"));
        assertEquals("LOW_MAC", record(out, "excluded", "border").get("REASON"));
        assertEquals(.8, Double.parseDouble(record(out, "dosages", "border").get("MAC")), 1e-15);
        assertEquals("ADD", record(run(0, true, false, "--min-mac", "0.8"), "results", "border").get("TEST"));
    }

    @Test void reversingReferenceReversesEffect() throws Exception {
        var forward = record(run(0, true, false), "results", "fraction");
        var other = record(run(0, true, false, "--allele-order", "last"), "results", "fraction");
        assertEquals("AT", forward.get("ALLELE0"));
        assertEquals("AT", other.get("ALLELE1"));
        assertEquals(-Double.parseDouble(forward.get("BETA")), Double.parseDouble(other.get("BETA")), 1e-11);
        assertEquals(Double.parseDouble(forward.get("INFO")), Double.parseDouble(other.get("INFO")), 1e-13);
    }

    @Test void binaryCaseFrequenciesIgnoreMissingGenotypes() throws Exception {
        var row = record(run(0, true, true), "dosages", "fraction");
        assertEquals("7", row.get("N_CASES"));
        assertEquals("8", row.get("N_CONTROLS"));
        assertEquals((4 * 1.2 + 3)/14, Double.parseDouble(row.get("A1FREQ_CASES")), 1e-13);
        assertEquals((4 * 1.2 + 3)/16, Double.parseDouble(row.get("A1FREQ_CONTROLS")), 1e-13);
    }

    @Test void xUncompensatedPreservesUncertaintyAndReportsNoHardCalls() throws Exception {
        write("X");
        var out = run(0, true, true, "--genome-build", "b38", "--skip-dosage-comp", "true");
        var row = record(out, "dosages", "fraction");
        assertEquals("22", row.get("AN"));
        assertEquals(4.8 + 6, Double.parseDouble(row.get("AC")), 1e-13);
        assertEquals(10.8/22, Double.parseDouble(row.get("A1FREQ")), 1e-13);
        assertEquals(10.8/15, Double.parseDouble(row.get("MEAN_DOSAGE")), 1e-13);
        assertEquals(5.4/10, Double.parseDouble(row.get("A1FREQ_CASES")), 1e-13);
        assertEquals(5.4/12, Double.parseDouble(row.get("A1FREQ_CONTROLS")), 1e-13);
        assertEquals("NA", record(out, "x-variants", "fraction").get("N_HET_MALE"));
        assertEquals(8 * .56, Double.parseDouble(row.get("POSTERIOR_VARIANCE_SUM")), 1e-13);
    }

    @Test void legacyBgenProfilePreservesActualSampleSexAndWarns() throws Exception {
        write("23");
        var out = run(0, true, false, "--genome-build", "b38", "--x-profile", "2.2.4", "--sex-specific", "male");
        assertEquals("8", record(out, "results", "certain").get("N"));
        assertEquals("8", record(out, "x-variants", "certain").get("AN"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Oxford header"));
    }

    @Test void noInferredSexForEmbeddedIds() throws Exception {
        run(2, false, false, "--sex-specific", "female");
        write("X");
        run(2, true, false);
        run(2, false, false, "--genome-build", "b38");
    }

    @Test void sampleMismatchAndCorruptLateBlockCannotPublishPartialResults() throws Exception {
        String original = Files.readString(sample);
        Files.writeString(sample, original.replace("F i15 ", "F other "));
        run(2, true, false);
        Files.writeString(sample, original);
        Files.write(bgen, Arrays.copyOf(Files.readAllBytes(bgen), (int)Files.size(bgen)-1));
        run(2, true, false);
    }

    @Test void missingInputSkipsButInvalidFiltersFail() throws Exception {
        for (String bound : List.of("-0.01", "1.1", "NaN", "Infinity"))
            run(2, true, false, "--min-info", bound);
        run(2, true, false, "--min-mac", "0.4");
        run(2, true, true, "--min-mac", "100");
        run(2, true, false, "--format", "bed");
        sample = dir.resolve("missing.sample");
        run(3, true, false);
        bgen = dir.resolve("missing.bgen");
        run(3, false, false);
    }
}
