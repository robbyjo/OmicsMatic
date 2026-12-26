/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.*;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class SangerReportsTest {
    private static SangerReports.Evidence read(String total, String errors, String doubles, String shown)
            throws IOException {
        return SangerReports.evidence(Map.of("SNP_PAIRS", total, "ERROR_PAIRS", errors,
                "DOUBLE_ERROR_PAIR_COUNT", doubles, "DOUBLE_ERROR_FRACTION", shown, "PASS_FAIL", "PASS"));
    }

    @Test void publicSummaryRetainsExactCounts() throws IOException {
        assertEquals(new SangerReports.Evidence("26/1032256", "2.51875e-05", "PASS", "AGREE"),
                read("1032256", "920", "26", "2.51875e-05"));
        assertEquals("1/128", read("128", "1", "1", "0.0078125").ratio());
        assertEquals("0/1", read("1", "0", "0", "0").ratio());
    }

    @Test void compareBeforeRounding() throws IOException {
        for (int n : List.of(499999, 500000, 500001)) {
            var ev = read("" + n, "1000", "1000", "0.002");
            assertEquals("1000/" + n, ev.ratio());
            assertEquals(n == 500001 ? "ROUNDING" : "AGREE", ev.comparison());
        }
        assertEquals("AGREE", read("2147483647", "2147483647", "2147483647", "1").comparison());
    }

    @Test void zeroPairsNeverMeanZeroError() throws IOException {
        for (String undefined : List.of("NaN", "-nan", "-")) {
            var ev = read("0", "0", "0", undefined);
            assertEquals("-", ev.ratio());
            assertEquals("ZERO_PAIRS", ev.comparison());
        }
        assertThrows(IOException.class, () -> read("0", "0", "0", "0"));
        assertThrows(IOException.class, () -> read("1", "0", "0", "NaN"));
    }

    @Test void requireConsistentOriginalCountsAndDisplay() {
        assertThrows(IOException.class, () -> read("100", "101", "1", ".01"));
        assertThrows(IOException.class, () -> read("100", "1", "2", ".02"));
        assertThrows(IOException.class, () -> read("100", "1", "1", ".02"));
        assertThrows(IOException.class, () -> read("100", "1", "1", "1"));
        for (String bad : List.of("1.0", "-1", "2147483648", "1E9", "", "0/0"))
            assertThrows(IOException.class, () -> read(bad, "0", "0", "0"));
    }

    @Test void requireFlagAndAllFields() {
        var data = new HashMap<>(Map.of("SNP_PAIRS", "100", "ERROR_PAIRS", "1", "DOUBLE_ERROR_PAIR_COUNT", "1",
                "DOUBLE_ERROR_FRACTION", ".01", "PASS_FAIL", "PASS"));
        for (String field : List.copyOf(data.keySet())) {
            String removed = data.remove(field);
            assertThrows(IOException.class, () -> SangerReports.evidence(data));
            data.put(field, removed);
        }
        data.put("PASS_FAIL", "UNKNOWN");
        assertThrows(IOException.class, () -> SangerReports.evidence(data));
    }
}
