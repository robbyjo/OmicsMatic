/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.SevenBridgesQc.evaluate;
import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import org.junit.jupiter.api.Test;

class SevenBridgesQcTest {
    @Test void exactOnePercentRequiresDoubleError() throws IOException {
        assertEquals("PASS", evaluate("0.0099999999999999999999999", "-", ".95", "1", "101", "0").contamination());
        assertEquals("PASS", evaluate("0", "1", ".95", "1", "101", "-").contamination());
        assertEquals(new SevenBridgesQc.Result("MISSING", "PASS", "PASS", "PASS", "HOLD", "NOT_REACHED"),
                evaluate("1e-2", "-", ".95", "1", "101", "-"));
        assertEquals("PASS", evaluate("0.01", ".001999999999999999999999", ".95", "1", "101", "0").contamination());
        assertEquals("FAIL", evaluate("0.01", ".002", ".95", "1", "101", "-").contamination());
    }

    @Test void exactReadHapsCountsUseStrictThreshold() throws IOException {
        for (String counts : new String[]{"0/1", "1/501", "2/1001", "0002/01001"})
            assertEquals("PASS", evaluate(".01", counts, ".95", "1", "150", "0").contamination());
        for (String counts : new String[]{"1/500", "2/1000", "2/999", "1/1"})
            assertEquals("FAIL", evaluate(".01", counts, ".95", "1", "150", "-").contamination());
    }

    @Test void neighboringLargeCountsAreDistinct() throws IOException {
        String total = "/5" + "0".repeat(58);
        String below = "9".repeat(56);
        String equal = "1" + "0".repeat(56);
        String above = "1" + "0".repeat(55) + "1";
        assertEquals("PASS", evaluate(".02", below + total, "1", "1", "150", "-").contamination());
        assertEquals("FAIL", evaluate(".02", equal + total, "1", "1", "150", "-").contamination());
        assertEquals("FAIL", evaluate(".02", above + total, "1", "1", "150", "-").contamination());
    }

    @Test void countsRequireValidIntegerPairAndDoNotReplaceFreemix() {
        for (String counts : new String[]{"0/0", "1/0", "2/1", "-1/2", "0/-1", "+1/500", "0/", "/2", "1//2",
                "1/2/3", "1.0/2", "1/1e3", " 1/2", "0/1 ", "1/ 2", "0/" + "1".repeat(127)}) {
            assertThrows(IOException.class, () -> evaluate("0", counts, "1", "1", "150", "-"));
            assertThrows(IOException.class, () -> evaluate("0", "-", counts, "1", "150", "-"));
            assertThrows(IOException.class, () -> evaluate("0", "-", "1", counts, "150", "-"));
            assertThrows(IOException.class, () -> evaluate("0", "-", "1", "1", "150", counts));
        }
        assertThrows(IOException.class, () -> evaluate("1/500", "-", "1", "1", "150", "-"));
    }

    @Test void exactFractionsSeparateCoveragePairAndNrdTies() throws IOException {
        assertEquals("TOP_UP", evaluate("0", "-", "94/99", "1", "101", "-").phase2());
        assertEquals("FAIL", evaluate("0", "-", "19/20", "95/100", "101", "-").phase2());
        assertEquals("FAIL", evaluate("0", "-", "19/20", "20/21", "101", "1/50").identity());
        String above = "95" + "0".repeat(29) + "1/1" + "0".repeat(32);
        String below = "1" + "9".repeat(30) + "/1" + "0".repeat(32);
        assertEquals("PASS", evaluate("0", "-", "19/20", above, "101", below).identity());
    }

    @Test void exactFivePercentCannotBeRescued() throws IOException {
        assertEquals("PROCEED", evaluate(".04999999999999999999999", "0", ".95", "1", "101", "-").phase2());
        assertEquals("FAIL", evaluate(".05", "0", ".95", "1", "101", "-").phase2());
        assertEquals("FAIL", evaluate("1", "-", "1", "1", "101", "-").contamination());
    }

    @Test void coverageIncludesEqualityButPairsAndLengthExcludeIt() throws IOException {
        assertEquals(new SevenBridgesQc.Result("PASS", "PASS", "PASS", "PASS", "PROCEED", "PASS"),
                evaluate("0", "-", "95E-2", ".95000000000000000000000001", "101", "0"));
        assertEquals(new SevenBridgesQc.Result("PASS", "PASS", "FAIL", "PASS", "FAIL", "NOT_REACHED"),
                evaluate("0", "-", ".95", ".95", "101", "-"));
        assertEquals(new SevenBridgesQc.Result("PASS", "PASS", "PASS", "FAIL", "FAIL", "NOT_REACHED"),
                evaluate("0", "-", ".95", "1", "100", "-"));
    }

    @Test void onlyIsolatedLowCoverageQualifiesForTopUp() throws IOException {
        assertEquals(new SevenBridgesQc.Result("PASS", "FAIL", "PASS", "PASS", "TOP_UP", "NOT_REACHED"),
                evaluate("0.02", "1.5e-3", ".94999999999999999999999999", ".96", "150", "-"));
        assertEquals("HOLD", evaluate(".02", "-", "0", "1", "150", "-").phase2());
        assertEquals("FAIL", evaluate(".02", ".002", "0", "1", "150", "-").phase2());
        assertEquals("FAIL", evaluate("0", "-", "0", ".95", "150", "-").phase2());
        assertEquals("FAIL", evaluate("0", "-", "0", "1", "90", "-").phase2());
        assertEquals("FAIL", evaluate(".02", "-", "0", "0", "150", "-").phase2());
    }

    @Test void phaseThreeRequiresIdentityBelowTwoPercent() throws IOException {
        assertEquals("MISSING", evaluate("0", "-", "1", "1", "150", "-").identity());
        assertEquals("PASS", evaluate("0", "-", "1", "1", "150", ".01999999999999999999999").identity());
        assertEquals("FAIL", evaluate("0", "-", "1", "1", "150", "2e-2").identity());
        assertEquals("FAIL", evaluate("0", "-", "1", "1", "150", "1").identity());
    }

    @Test void rejectPrematureIdentityForAllNonProceedStates() {
        assertThrows(IOException.class, () -> evaluate(".05", "-", "1", "1", "150", "0"));
        assertThrows(IOException.class, () -> evaluate(".02", "-", "1", "1", "150", "0"));
        assertThrows(IOException.class, () -> evaluate("0", "-", "0", "1", "150", "0"));
    }

    @Test void rejectMalformedFractionsEvenWhenDoubleErrorIsOptional() {
        for (String value : new String[]{null, "", " ", " 0", "0 ", ".", "1%", "NA", "NaN", "Infinity",
                "-0.01", "1.00000000000000000001", "0x1p-2", "1e", "1e-999999", "0".repeat(129), "０"}) {
            assertThrows(IOException.class, () -> evaluate(value, "-", "1", "1", "150", "-"));
            assertThrows(IOException.class, () -> evaluate("0", value, "1", "1", "150", "-"));
            assertThrows(IOException.class, () -> evaluate("0", "-", value, "1", "150", "-"));
            assertThrows(IOException.class, () -> evaluate("0", "-", "1", value, "150", "-"));
            assertThrows(IOException.class, () -> evaluate("0", "-", "1", "1", "150", value));
        }
    }

    @Test void requiredMeasurementsAndPositiveBaseCounts() {
        assertThrows(IOException.class, () -> evaluate("-", "-", "1", "1", "150", "-"));
        assertThrows(IOException.class, () -> evaluate("0", "-", "-", "1", "150", "-"));
        assertThrows(IOException.class, () -> evaluate("0", "-", "1", "-", "150", "-"));
        for (String value : new String[]{null, "", "-", " 100", "100 ", "100.0", "1e2", "0", "-42", "NaN",
                "2147483648", "9999999999999"})
            assertThrows(IOException.class, () -> evaluate("0", "-", "1", "1", value, "-"));
    }
}
