/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.List;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class PlinkImportCallsTest {
    private static PlinkImportCalls decoder(String policy) throws IOException {
        var calls = new PlinkImportCalls(policy, -1, -1, -1);
        calls.format("GT");
        return calls;
    }

    @Test void packsAltFirstAndRetainsCountsAcrossFormats() throws IOException {
        var calls = decoder("error");
        int packed = calls.code("1/1") | calls.code(".") << 2 | calls.code("1|0") << 4 | calls.code("0/0") << 6;
        assertEquals(0xe4, packed);
        assertEquals(2, calls.code("0/1"));
        assertEquals(2, calls.code("1/0"));
        assertEquals(1, calls.code("./."));
        calls.format("GT:AD");
        assertEquals(0, calls.code("1|1:0,10"));
        assertEquals(3, calls.code("0|0:10,0"));
        assertEquals(2, calls.code("0|1:4,6"));
        assertEquals(1, calls.code(".|.:."));
        assertEquals(5, calls.phased());
        assertEquals(0, calls.halfCalls());
        assertEquals(0, calls.masked());
    }

    @Test void resolvesBothHalfCallOrientationsAndRejectsTrueHaploids() throws IOException {
        var strict = decoder("error");
        var missing = decoder("missing");
        var reference = decoder("reference");
        var haploid = decoder("haploid");
        for (var gt : List.of("./1", "1/.", ".|1", "1|.", "./0", "0/.", ".|0", "0|.")) {
            assertThrows(IOException.class, () -> strict.code(gt));
            assertEquals(1, missing.code(gt));
            assertEquals(gt.contains("1") ? 2 : 3, reference.code(gt));
            assertEquals(gt.contains("1") ? 0 : 3, haploid.code(gt));
        }
        for (var calls : List.of(missing, reference, haploid)) {
            assertEquals(8, calls.halfCalls());
            assertEquals(4, calls.phased());
            assertEquals(0, calls.masked());
            for (var gt : List.of("0", "1")) assertThrows(IOException.class, () -> calls.code(gt));
        }
        assertEquals(0, strict.halfCalls());
        assertEquals(0, strict.phased());
    }

    @Test void appliesInclusiveLimitsOnceAndOnlyToPresentValues() throws IOException {
        var calls = new PlinkImportCalls("reference", 5, 20, 30);
        calls.format("GT:DP:GQ:AD");
        for (var cell : List.of("0/1", "0/1:.", "0/1:.:.", "0/1:.:30", "0/1:5", "0/1:20:30:1,2"))
            assertEquals(2, calls.code(cell));
        assertEquals(0, calls.masked());
        for (var cell : List.of("0/1:4", "0/1:21:.", "0/1:.:29", "1|.:0:0"))
            assertEquals(1, calls.code(cell));
        assertEquals(1, calls.code("./.:0:0"));
        assertEquals(4, calls.masked());
        assertEquals(1, calls.halfCalls());
        assertEquals(1, calls.phased());
        calls.format("GT:GQ:PL:DP");
        assertEquals(3, calls.code("0/0:30:0,5,10:5"));
        assertEquals(1, calls.code("0/0:30:0,5,10:4"));
        assertEquals(1, calls.code("0/0:29"));
        calls.format("GT:AD");
        assertEquals(0, calls.code("1/1:0,1"));
        assertEquals(6, calls.masked());
    }

    @Test void rejectsInvalidFormatAndDoesNotReusePreviousLayout() throws IOException {
        var calls = decoder("error");
        for (var format : List.of("", "DP", "DP:GT", "GT:GT", "GT:DP:DP", "GT:", "GT::GQ", "GT: ")) {
            assertThrows(IOException.class, () -> calls.format(format));
            assertThrows(IOException.class, () -> calls.code("0/0"));
        }
        calls.format("GT:DP");
        assertEquals(3, calls.code("0/0:2147483647"));
    }

    @Test void validatesAllFieldsBeforeCountingEvenWhenMasked() throws IOException {
        var calls = new PlinkImportCalls("haploid", 10, -1, -1);
        calls.format("GT:DP:GQ:AD");
        for (var cell : List.of("", "0/", "/0", "1|", "0//0", "0/1/0", "0:10", "1:2", ":1", "0/2",
                "a|1", "0-1", "0/1:", "0/1::2", "0/1:.:.:.:.", "1|.:1:privateValue", "0/1:1:2:a b",
                "0/1:-1", "0/1:1.0", "0/1:2147483648", "0/1:1:+1", ".:0:2e1", "0/1:1:2147483648")) {
            var error = assertThrows(IOException.class, () -> calls.code(cell));
            assertFalse(error.getMessage().contains("privateValue"));
        }
        assertEquals(0, calls.masked());
        assertEquals(0, calls.phased());
        assertEquals(0, calls.halfCalls());
    }

    @Test void validatesThresholdsAndPolicy() {
        assertThrows(IllegalArgumentException.class, () -> new PlinkImportCalls("unknown", -1, -1, -1));
        assertThrows(IllegalArgumentException.class, () -> new PlinkImportCalls("error", 2, 1, -1));
        assertThrows(IllegalArgumentException.class, () -> new PlinkImportCalls("missing", -2, -1, -1));
        assertThrows(IllegalArgumentException.class, () -> new PlinkImportCalls("haploid", 0, -2, -1));
        assertThrows(IllegalArgumentException.class, () -> new PlinkImportCalls("reference", 0, 0, -2));
    }
}
