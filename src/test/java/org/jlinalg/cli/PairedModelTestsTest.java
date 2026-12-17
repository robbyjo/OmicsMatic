/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PairedModelTestsTest {
    @TempDir Path dir;
    private static final String HEADER = "id\treference_p\talternative_p";
    private final Map<String,Object> meta = new HashMap<>();
    private final List<String> warnings = new ArrayList<>();

    private void run(String table) throws IOException {
        Path input = Files.writeString(dir.resolve("pairs.tsv"), table);
        PairedModelTests.correlate(input, dir, meta, warnings);
    }

    private void check(String line, String stratum, int n, double r, double p) {
        String[] fields = line.split("\t", -1);
        assertEquals(4, fields.length);
        assertEquals(stratum, fields[0]);
        assertEquals(n, Integer.parseInt(fields[1]));
        assertEquals(r, Double.parseDouble(fields[2]), 1e-13);
        assertEquals(p, Double.parseDouble(fields[3]), 1e-13);
    }

    @Test void retainsUnfilteredPairsAndFirstAppearanceOfStrata() throws IOException {
        run(HEADER + "\tstratum\n"
                + "a\t0\t0\tz\n" + "a\t0\t1\ta\n"
                + "b\t0.5\t1\tz\n" + "b\t0.5\t0.5\ta\n"
                + "c\t1\t0.5\tz\n" + "c\t1\t0\ta\n");
        var lines = Files.readAllLines(dir.resolve("correlation.tsv"));
        assertEquals(3, lines.size());
        assertEquals("stratum\tn\tpearson_r\tp", lines.get(0));
        // For n = 3 and r = 1/2, t = 1/sqrt(3) has a Cauchy null distribution.
        check(lines.get(1), "z", 3, .5, 2.0 / 3);
        check(lines.get(2), "a", 3, -1, 0);
        assertEquals(6, meta.get("input_rows"));
        assertEquals(2, meta.get("strata"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("Preselect")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("calibration")));
    }

    @Test void unnamedStratumHandlesTinyProbabilitiesWithoutLosingVariation() throws IOException {
        run(HEADER + "\na\t0\t0\nb\t1e-300\t2e-300\nc\t2e-300\t1e-300\n");
        check(Files.readAllLines(dir.resolve("correlation.tsv")).get(1), "all", 3, .5, 2.0 / 3);
    }

    @Test void zeroCorrelationUsesBothTails() throws IOException {
        run(HEADER + "\na\t0\t1\nb\t1\t0\nc\t0\t0\nd\t1\t1\n");
        check(Files.readAllLines(dir.resolve("correlation.tsv")).get(1), "all", 4, 0, 1);
    }

    @Test void rejectsMalformedOrDegenerateRowsWithoutWritingPartialResults() {
        String first = "a\t0\t0\nb\t1\t1\n";
        for (String last : new String[]{"", "a\t.5\t.2", "\t.5\t.2", "c\tNaN\t.5", "c\t.5\tInfinity",
                "c\t-.1\t.5", "c\t.5\t1.1", "c\t.5", "c\t.5\t", "c\t\t.2"}) {
            assertThrows(IOException.class, () -> run(HEADER + "\n" + first + last + "\n"));
        }
        for (String p : new String[]{"1e-400", "-1e-400", "1.00000000000000001"}) {
            assertThrows(IOException.class, () -> run(HEADER + "\na\t" + p + "\t0\nb\t1\t1\nc\t.2\t.1\n"));
        }
        for (String malformed : new String[]{
                HEADER + "\n",
                "id\treference_p\n" + first,
                HEADER + "\na\t1\t0\nb\t1\t1\nc\t1\t.2\n",
                HEADER + "\na\t0\t.1\nb\t1\t.1\nc\t.2\t.1\n",
                HEADER + "\tstratum\na\t0\t1\tz\nb\t1\t0\tz\nc\t.5\t.5\tz\nd\t.5\t.5\ta\n",
                HEADER + "\tstratum\na\t0\t1\tz\nb\t1\t0\tz\nc\t.5\t.5\tz\nd\t.5\t.5\t\n"}) {
            assertThrows(IOException.class, () -> run(malformed));
        }
        assertFalse(Files.exists(dir.resolve("correlation.tsv")));
    }

    @Test void likelihoodUsesParameterDifferenceAndDirectChiSquareSurvival() throws IOException {
        var lrt = PairedModelTests.likelihood(-120, 17, -20, 19);
        assertEquals(200, lrt.statistic());
        assertEquals(2, lrt.df());
        assertEquals(Math.exp(-100), lrt.p(), 1e-56);
        var equal = PairedModelTests.likelihood(-4, 1, -4, 2);
        assertEquals(0, equal.statistic());
        assertEquals(1, equal.p());
    }

    @Test void likelihoodRejectsInvalidOrderDegreesAndNonfiniteArithmetic() {
        assertThrows(IOException.class, () -> PairedModelTests.likelihood(-3, 2, -4, 4));
        assertThrows(IOException.class, () -> PairedModelTests.likelihood(-4, 0, -3, 2));
        assertThrows(IOException.class, () -> PairedModelTests.likelihood(-4, 2, -3, 2));
        assertThrows(IOException.class, () -> PairedModelTests.likelihood(-4, 3, -3, 2));
        assertThrows(IOException.class, () -> PairedModelTests.likelihood(Double.NaN, 2, -3, 4));
        assertThrows(IOException.class, () -> PairedModelTests.likelihood(-4, 2, Double.POSITIVE_INFINITY, 4));
        assertThrows(IOException.class, () -> PairedModelTests.likelihood(-Double.MAX_VALUE, 2, 0, 4));
    }
}
