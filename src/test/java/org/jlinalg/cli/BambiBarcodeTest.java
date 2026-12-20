/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.jlinalg.cli.BambiBarcode.Entry;
import org.jlinalg.cli.BambiBarcode.Settings;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class BambiBarcodeTest {
    @TempDir Path dir;
    private static final String HEADER = "barcode_sequence\tbarcode_name\tlibrary_name\tsample_name\tdescription\n";
    private static final String TWO = "AAAA\tB\tlib1\tsample1\tFirst sample\n"
            + "AACC\tA\tlib2\tsample2\tSecond sample\n";
    private static final Settings DEFAULT = new Settings("0.14.0");

    private BambiBarcode sheet(String rows, Settings settings) throws IOException {
        Path path = Files.writeString(dir.resolve("sheet.tsv"), rows);
        return BambiBarcode.load(path, settings);
    }

    @ParameterizedTest
    @ValueSource(strings = {"0.11.1", "0.11.2", "0.12.0", "0.12.1", "0.12.2", "0.13.1", "0.14.0"})
    void commonDefaultsMetadataOrderAndReadGroups(String version) throws IOException {
        Settings settings = new Settings(version);
        assertEquals(new Settings(version, 2, 1, 1, false, 15), settings);
        var decoder = sheet(HEADER + TWO, settings);
        var missing = new Entry("NNNN", "0", "", "", "");
        var first = new Entry("AAAA", "B", "lib1", "sample1", "First sample");
        var second = new Entry("AACC", "A", "lib2", "sample2", "Second sample");
        assertEquals(List.of(missing, first, second), decoder.entries());
        assertFalse(missing.assigned());
        assertEquals("rg#0", missing.readGroup("rg"));
        assertTrue(second.assigned());
        assertEquals("flow.1#A", second.readGroup("flow.1"));
        assertThrows(UnsupportedOperationException.class, () -> decoder.entries().clear());

        assertEquals(new BambiBarcode.Match(first, "AAAA", 0, 0, "MATCH"), decoder.decode("AAAA", "!!!!"));
        assertEquals(new BambiBarcode.Match(second, "ATCC", 0, 1, "MATCH"), decoder.decode("ATCC", null));
        assertEquals(new BambiBarcode.Match(missing, "AAAC", 0, 4, "AMBIGUOUS"), decoder.decode("AAAC", null));
        assertEquals(new BambiBarcode.Match(missing, "AGGT", 0, 4, "MISMATCHES"), decoder.decode("AGGT", null));
        assertEquals(new BambiBarcode.Match(missing, "ANNN", 3, 1, "NO_CALLS"), decoder.decode("ANNN", null));
    }

    @Test void onlyUppercaseNIsAWildcardAndTheDummyIsInTheExactLookup() throws IOException {
        var decoder = sheet("sequence\tname\nAAAA\tB", DEFAULT);
        assertEquals(new Entry("AAAA", "B", "", "", ""), decoder.entries().get(1));
        assertEquals(0, decoder.decode("NANA", null).mismatches());
        assertEquals(2, decoder.decode("NANA", null).noCalls());
        for (String tag : List.of("nAAA", ".AAA")) {
            var match = decoder.decode(tag, null);
            assertTrue(match.entry().assigned());
            assertEquals(1, match.noCalls());
            assertEquals(1, match.mismatches());
        }
        assertEquals(1, decoder.decode("aAAA", null).mismatches());
        assertEquals(0, decoder.decode("aAAA", null).noCalls());
        assertEquals("MISMATCHES", decoder.decode("n.AA", null).reason());
        var shortIndex = sheet("sequence\tname\nAA\tB\n", DEFAULT);
        assertEquals("UNASSIGNED_INDEX", shortIndex.decode("NN", null).reason());
        assertFalse(shortIndex.decode("NN", null).entry().assigned());
    }

    @Test void deltaZeroUsesFirstRowForTiesAndLargerDeltaCanRejectAnExactMatch() throws IOException {
        var decoder = sheet(HEADER + TWO, new Settings("0.12.0", 2, 1, 0, false, 15));
        assertEquals("B", decoder.decode("AAAC", null).entry().name());
        var strict = sheet(HEADER + TWO, new Settings("0.11.2", 2, 1, 3, false, 15));
        assertEquals("DELTA", strict.decode("AAAA", null).reason());
        var gap = sheet(HEADER + TWO, new Settings("0.13.1", 2, 1, 2, false, 15));
        assertEquals("B", gap.decode("AAAA", null).entry().name());
        var singleton = sheet(HEADER + "AAAA\tB\n", new Settings("0.14.0", 2, 1, 5, false, 15));
        assertTrue(singleton.decode("AAAA", null).entry().assigned());
        assertEquals("DELTA", singleton.decode("GAAA", null).reason());
    }

    @Test void qualityThresholdIsInclusiveAndZeroFallsBackToFifteen() throws IOException {
        for (int threshold : List.of(0, 15)) {
            var decoder = sheet(HEADER + "AAAA\tB\n", new Settings("0.12.2", 2, 0, 1, true, threshold));
            var masked = decoder.decode("CAAA", "0III"); // ASCII 48 = Phred 15
            assertEquals("NAAA", masked.observed());
            assertEquals(1, masked.noCalls());
            assertEquals("B", masked.entry().name());
            assertFalse(decoder.decode("CAAA", "1III").entry().assigned());
            assertFalse(decoder.decode("CAAA", null).entry().assigned());
            assertEquals(".AAA", decoder.decode(".AAA", "!III").observed());
            assertEquals("NO_CALLS", decoder.decode("AAAA", "!!!!").reason());
            assertThrows(IOException.class, () -> decoder.decode("CAAA", "III"));
            assertThrows(IOException.class, () -> decoder.decode("CAAA", " III"));
        }
    }

    @Test void dualIndexesUseWholePairDistanceAndTruncationRestoresUnmaskedCalls() throws IOException {
        var settings = new Settings("0.14.0", 2, 1, 1, true, 15);
        var decoder = sheet(HEADER + "AAA-GG\tleft\nCCC-TT\tright\n", settings);
        assertEquals("NNN-NN", decoder.entries().get(0).sequence());
        assertEquals("left", decoder.decode("AAA-GT", null).entry().name());
        assertEquals("MISMATCHES", decoder.decode("AAA-TT", null).reason());
        assertEquals("MISMATCHES", decoder.decode("AAG-GT", null).reason());
        var masked = decoder.decode("AAA-GG", "II! !I");
        assertEquals("AAN-NG", masked.observed());
        assertEquals("left", masked.entry().name());
        for (String bc : List.of("AAAC-GG", "AAA-GGA", "AAAC-GGA")) {
            var trimmed = decoder.decode(bc, "!".repeat(bc.length()));
            assertEquals("AAA-GG", trimmed.observed());
            assertEquals(0, trimmed.noCalls());
            assertEquals("left", trimmed.entry().name());
        }
        var single = sheet(HEADER + "AAA\tone\n", settings);
        assertEquals("AAA", single.decode("AAAC", "!!!!").observed());
    }

    @Test void invalidTagsCannotProduceAnAccidentalPrefixMatch() throws IOException {
        var decoder = sheet(HEADER + "AAA-GG\tleft\n", DEFAULT);
        for (String invalid : List.of("", "AAA", "AAA-G", "AA-GG", "AAA+GG", "AAA--GG", "AAA-GG-T",
                "AAR-GG", "-GG", "AAA-", "AAA- G")) {
            assertThrows(IOException.class, () -> decoder.decode(invalid, null), invalid);
        }
        assertThrows(IOException.class, () -> decoder.decode(null, null));
        var single = sheet(HEADER + "AAAA\tname\n", new Settings("0.11.1"));
        assertThrows(IOException.class, () -> single.decode("AAA", null));
        assertThrows(IOException.class, () -> single.decode("AAAA-GG", null));
    }

    @Test void unsafeSheetsAndSettingsFailWithoutPrintingSampleValues() throws IOException {
        for (String invalid : List.of("", "AAAA\tB\nAACC\tA\n", HEADER, HEADER + "\n",
                HEADER + "AAA\tB\nAAA\tC\n", HEADER + "AAA\tB\nCCC\tB\n",
                HEADER + "AAA\t0\n", HEADER + "AAA\tB#C\n", HEADER + "AA-A\tB\nA-AA\tA\n",
                HEADER + "AA\tB\nA\tC\n", HEADER + "AAA-GG\tB\nAAA-G\tA\n",
                HEADER + "AN\tname\n", HEADER + "AAA\tB\t\tprivate-sample\n",
                HEADER + "AAA\tB\tlib\tprivate-sample\t" + "x".repeat(8190),
                HEADER + "A".repeat(64) + "\tB\n", HEADER + "A-" + "G".repeat(63) + "\tB\n")) {
            var error = assertThrows(IOException.class, () -> sheet(invalid, DEFAULT));
            assertFalse(error.getMessage().contains("private-sample"));
        }
        var crlf = assertThrows(IOException.class, () -> sheet(HEADER + "AAA\tB\r\n", DEFAULT));
        assertTrue(crlf.getMessage().contains("LF line endings"));
        for (var invalid : List.of(new Settings("0.15.0"), new Settings("0.14.0", -1, 1, 1, true, 0),
                new Settings("0.11.2", 2, 1, 1, true, 94))) {
            assertThrows(IOException.class, () -> sheet(HEADER + TWO, invalid));
        }
    }
}
