/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.*;
import static org.junit.jupiter.api.Assertions.*;

class SaigeGeneGroupsTest {
    @TempDir(cleanup = CleanupMode.NEVER) Path root;
    private static final SaigeGeneGroups.Limits LIMITS =
            new SaigeGeneGroups.Limits(100000, 100000, 10000, 100, 1000);

    private Path input(String text) throws IOException {
        Path path = root.resolve(UUID.randomUUID() + ".groups");
        Files.writeString(path, text, StandardCharsets.UTF_8);
        return path;
    }
    private SaigeGeneGroups.Parsed parse(String text) throws IOException {
        return SaigeGeneGroups.read(input(text), LIMITS, () -> { });
    }

    @Test void originalIdentifiersAnnotationsDuplicatesAndOrderAreLiteral() throws Exception {
        var parsed = parse("g.µ var 001 rs:2 001\ng.µ anno NA Inf NA\n"
                + "g.µ var rs:9\ng.µ anno A\n");
        assertFalse(parsed.weighted()); assertEquals(2, parsed.groups().size());
        assertEquals(List.of("001", "rs:2", "001"), parsed.groups().get(0).variants());
        assertEquals(List.of("NA", "Inf", "NA"), parsed.groups().get(0).annotations());
        assertEquals("g.µ", parsed.groups().get(1).name());
        assertEquals(2, parsed.groups().get(1).ordinal()); assertEquals(4, parsed.variantOccurrences());
    }

    @Test void thirdPhysicalLineSelectsUniformWholeFileWeightsWithoutNumericRepair() throws Exception {
        var parsed = parse("g var a b c d\ng anno A A B B\ng weight -0 NaN Inf -1e-9\n"
                + "h var z\nh anno A\nh weight 001.0\n");
        assertTrue(parsed.weighted());
        assertEquals(List.of("-0", "NaN", "Inf", "-1e-9"), parsed.groups().get(0).weightTokens());
        assertEquals(List.of("001.0"), parsed.groups().get(1).weightTokens());
        assertEquals(false, parsed.report().get("numeric_weight_validity_or_statistical_eligibility_proved"));
    }

    @Test void unicodeSpaceInsideIdentifiersRemainsLiteralRatherThanASeparator() throws Exception {
        var parsed = parse("gene\u00a0literal var rs\u2003literal\ngene\u00a0literal anno A\u00a0B\n");
        assertEquals("gene\u00a0literal", parsed.groups().get(0).name());
        assertEquals(List.of("rs\u2003literal"), parsed.groups().get(0).variants());
        assertEquals(List.of("A\u00a0B"), parsed.groups().get(0).annotations());
    }

    @Test void sourceCompatibleTrailingWhitespaceCrLfAndMissingFinalNewlineRemainCaptured() throws Exception {
        Path path = input("g\tvar\ta\tb \t\r\ng anno A B\r\n"); byte[] before = Files.readAllBytes(path);
        var parsed = SaigeGeneGroups.read(path, LIMITS, () -> { });
        assertEquals(List.of("a", "b"), parsed.groups().get(0).variants());
        assertArrayEquals(before, Files.readAllBytes(path));
        assertEquals(1, parse("g var a\ng anno A").groups().size());
        assertTrue(parse("").groups().isEmpty()); // Format only; never an admitted empty analysis.
    }

    @Test void malformedSourceBlocksAndMixedWholeFileLayoutsFailWithoutPrefixes() throws Exception {
        for (String bad : List.of(" g var a\ng anno A\n", "g vars a\ng anno A\n",
                "g var a\n", "g var a b\ng anno A\n", "g var a\nh anno A\n",
                "g var a\ng anno A\ng weights 1\n", "g var a\ng anno A\n\n",
                "g var a\ng anno A\nh var b\nh anno B\nh weight 1\n",
                "g var a\ng anno A\ng weight 1\nh var b\nh anno B\n")) {
            Path path = input(bad); byte[] before = Files.readAllBytes(path);
            assertThrows(IOException.class, () -> SaigeGeneGroups.read(path, LIMITS, () -> { }), bad);
            assertArrayEquals(before, Files.readAllBytes(path));
        }
    }

    @Test void wholeFileLineRegionAndOccurrenceCapacitiesNeverAdmitPartialData() throws Exception {
        Path path = input("g var a b\ng anno A B\nh var c\nh anno A\n");
        for (var limits : List.of(new SaigeGeneGroups.Limits(1, 100000, 10000, 100, 1000),
                new SaigeGeneGroups.Limits(100000, 1, 10000, 100, 1000),
                new SaigeGeneGroups.Limits(100000, 100000, 3, 100, 1000),
                new SaigeGeneGroups.Limits(100000, 100000, 10000, 1, 1000),
                new SaigeGeneGroups.Limits(100000, 100000, 10000, 100, 2)))
            assertThrows(IOException.class, () -> SaigeGeneGroups.read(path, limits, () -> { }));
    }

    @Test void gzipBytesRemainOriginalAndTruncationOrInvalidUtf8Fails() throws Exception {
        Path compressed = root.resolve("groups-no-extension");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(compressed))) {
            gzip.write("g var a\ng anno A\n".getBytes(StandardCharsets.UTF_8));
        }
        byte[] before = Files.readAllBytes(compressed);
        assertEquals(1, SaigeGeneGroups.read(compressed, LIMITS, () -> { }).groups().size());
        assertArrayEquals(before, Files.readAllBytes(compressed));
        Path truncated = root.resolve("truncated"); Files.write(truncated, Arrays.copyOf(before, before.length - 2));
        assertThrows(IOException.class, () -> SaigeGeneGroups.read(truncated, LIMITS, () -> { }));
        Path bad = root.resolve("invalid-utf8"); Files.write(bad, new byte[] {(byte)0xc0, (byte)0xaf});
        assertThrows(IOException.class, () -> SaigeGeneGroups.read(bad, LIMITS, () -> { }));
    }
}
