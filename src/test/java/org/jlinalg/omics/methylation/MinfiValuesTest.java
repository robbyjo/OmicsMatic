/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.omics.methylation;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.List;
import java.util.Optional;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.omics.methylation.MinfiValues.*;

class MinfiValuesTest {
    private static List<String[]> table(String name, int columns) throws IOException {
        var stream = MinfiValuesTest.class.getResourceAsStream("/org/jlinalg/omics/minfi-values/" + name);
        assertNotNull(stream, "Complete original reference fixture required: " + name);
        var rows = new ArrayList<String[]>();
        try (var reader = new BufferedReader(new InputStreamReader(stream, StandardCharsets.UTF_8))) {
            assertNotNull(reader.readLine());
            for (String line; (line = reader.readLine()) != null;) {
                String[] row = line.split("\t", -1); assertEquals(columns, row.length); rows.add(row);
            }
        }
        return rows;
    }
    private static void same(String expected, Value actual, String context) {
        Value e = Value.parse(expected);
        assertEquals(e.na(), actual.na(), context + " NA marker");
        if (Double.isNaN(e.number())) { assertTrue(Double.isNaN(actual.number()), context); return; }
        if (!Double.isFinite(e.number()) || e.number() == 0) {
            assertEquals(Double.doubleToRawLongBits(e.number()), Double.doubleToRawLongBits(actual.number()), context + " infinity/signed zero");
        } else {
            assertTrue(Double.isFinite(actual.number()), context);
            assertEquals(e.number(), actual.number(), Math.max(8 * Math.ulp(e.number()), 2e-14 * Math.abs(e.number())), context);
        }
    }
    @Test void everyOriginalIntensityRowAndSourceMarkerMatches() throws IOException {
        List<String[]> rows = table("methylset.tsv", 9); assertEquals(3456, rows.size());
        for (String[] r : rows) {
            Value m = Value.parse(r[0]), u = Value.parse(r[1]);
            var options = new BetaOptions(Value.parse(r[2]).number(), Double.parseDouble(r[3]), Boolean.parseBoolean(r[4]));
            String context = String.join(",", r);
            same(r[5], beta(m, u, options), context + " beta");
            same(r[6], methylM(m, u), context + " raw M");
            same(r[7], betaM(m, u, options), context + " beta-derived M");
            same(r[8], copyNumber(m, u), context + " CN");
        }
    }
    @Test void originalRatioTransformsKeepOverflowAndBoundaryValues() throws IOException {
        List<String[]> rows = table("ratio-transforms.tsv", 3); assertEquals(15, rows.size());
        for (String[] r : rows) {
            same(r[1], logit2(Value.parse(r[0])), r[0] + " logit2");
            same(r[2], inverseLogit2(Value.parse(r[0])), r[0] + " ilogit2");
        }
    }
    @Test void originalStoredAssayPrecedenceNeverRepairsMissingOrInconsistentValues() throws IOException {
        List<String[]> rows = table("ratio-assays.tsv", 4); assertEquals(168, rows.size());
        for (String[] r : rows) {
            Optional<Value> b = r[0].equals("ABSENT") ? Optional.empty() : Optional.of(Value.parse(r[0]));
            Optional<Value> m = r[1].equals("ABSENT") ? Optional.empty() : Optional.of(Value.parse(r[1]));
            same(r[2], ratioBeta(b, m), r[0] + "," + r[1] + " stored beta");
            same(r[3], ratioM(b, m), r[0] + "," + r[1] + " stored M");
        }
    }
    @Test void allOriginalDetectionProbeTypesAndControlSummariesMatch() throws IOException {
        List<String[]> rows = table("detection.tsv", 11); assertEquals(108, rows.size());
        for (String[] r : rows) {
            Value observed = detectionP(ProbeType.valueOf(r[1]), Value.parse(r[2]), Value.parse(r[3]),
                Value.parse(r[4]), Value.parse(r[5]), new Background(Value.parse(r[6]), Value.parse(r[7])),
                new Background(Value.parse(r[8]), Value.parse(r[9])));
            same(r[10], observed, String.join(",", r));
        }
    }
    @Test void invalidScalarOptionsAndAmbiguousNumericTokensAreRejected() {
        for (double offset : new double[]{-1, Double.NaN}) assertThrows(IllegalArgumentException.class, () -> new BetaOptions(offset, 0, true));
        for (double threshold : new double[]{-1e-10, .5000001, Double.NaN, Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class, () -> new BetaOptions(0, threshold, true));
        assertDoesNotThrow(() -> new BetaOptions(Double.POSITIVE_INFINITY, .5, true));
        for (String token : List.of("", " NA", "Infinity", "1e999", "null", "0x1.0p3"))
            assertThrows(IllegalArgumentException.class, () -> Value.parse(token));
        assertThrows(IllegalArgumentException.class, () -> ratioBeta(Optional.empty(), Optional.empty()));
        assertThrows(IllegalArgumentException.class, () -> ratioM(Optional.empty(), Optional.empty()));
    }
}
