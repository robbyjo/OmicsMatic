/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.EOFException;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class PlinkImportIdsTest {
    @TempDir Path work;

    private static BitSet positions(int... indices) {
        var result = new BitSet();
        for (int index : indices) result.set(index);
        return result;
    }

    private static List<Path> children(Path directory) throws IOException {
        try (var paths = Files.list(directory)) {
            return paths.toList();
        }
    }

    @Test void emptyCollectionAndOneShotResult() throws IOException {
        try (var ids = new PlinkImportIds(work)) {
            assertTrue(ids.duplicates().isEmpty());
            assertThrows(IllegalStateException.class, ids::duplicates);
            assertThrows(IllegalStateException.class, () -> ids.add("late"));
        }
        assertTrue(children(work).isEmpty());
    }

    @Test void literalIdsIncludeFirstAndEveryLaterOccurrence() throws IOException {
        assertEquals("Aa".hashCode(), "BB".hashCode());
        try (var ids = new PlinkImportIds(work)) {
            for (String id : List.of("Aa", "rs1", "RS1", "01", "1", "BB", "rs1", "Aa", "rs1"))
                ids.add(id);
            assertEquals(positions(0, 1, 6, 7, 8), ids.duplicates());
        }
        assertTrue(children(work).isEmpty());
    }

    @Test void matchesAcrossManyRunsAndWithinOneRunAgreeWithFullCounts() throws IOException {
        Path keep = Files.writeString(work.resolve("genotypes.bim"), "preserve");
        var input = new ArrayList<String>();
        var counts = new HashMap<String, Integer>();
        var random = new Random(902);
        // 129 sorted runs, with duplicate groups spanning both merge boundaries.
        for (int i = 0; i < 385; i++) {
            String id = i == 1 || i % 192 == 0 ? "boundary" : "rs" + random.nextInt(500);
            input.add(id);
            counts.merge(id, 1, Integer::sum);
        }
        var expected = new BitSet();
        for (int i = 0; i < input.size(); i++)
            if (counts.get(input.get(i)) > 1) expected.set(i);
        try (var ids = new PlinkImportIds(work, 3, 1024)) {
            for (String id : input) ids.add(id);
            assertEquals(expected, ids.duplicates());
        }
        assertEquals(List.of(keep), children(work));
        assertEquals("preserve", Files.readString(keep));
    }

    @Test void longIdsSpillByByteCountAndRetainTheirLastCharacter() throws IOException {
        String prefix = "a".repeat(16_383);
        try (var ids = new PlinkImportIds(work, 100, 20_000)) {
            ids.add(prefix + "C");
            ids.add(prefix + "G");
            ids.add(prefix + "C");
            assertEquals(2, children(children(work).get(0)).size());
            assertEquals(positions(0, 2), ids.duplicates());
        }
        assertTrue(children(work).isEmpty());
    }

    @Test void truncatedRunFailsAndReleasesAllScratchFiles() throws IOException {
        try (var ids = new PlinkImportIds(work, 1, 128)) {
            ids.add("rs1");
            ids.add("rs2");
            ids.add("rs1");
            Path run = children(children(work).get(0)).get(0);
            Files.write(run, new byte[0]);
            assertThrows(EOFException.class, ids::duplicates);
        }
        assertTrue(children(work).isEmpty());
    }

    @Test void rejectedIdDoesNotConsumeAPositionAndAbortedImportCleansUp() throws IOException {
        try (var ids = new PlinkImportIds(work, 1, 32_768)) {
            ids.add("rs1");
            for (String bad : List.of("", "has space", "\0", "\u00e9", "a".repeat(16_385)))
                assertThrows(IOException.class, () -> ids.add(bad));
            ids.add("rs1");
            assertEquals(positions(0, 1), ids.duplicates());
        }
        try (var aborted = new PlinkImportIds(work, 1, 32_768)) {
            aborted.add("rs2");
            aborted.add("rs3");
        }
        assertTrue(children(work).isEmpty());
    }
}
