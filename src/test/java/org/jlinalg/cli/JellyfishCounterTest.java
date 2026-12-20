/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.channels.FileChannel;
import java.nio.file.*;
import java.util.Set;
import java.util.stream.Collectors;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class JellyfishCounterTest {
    private static final int ONE_MIB_KEYS = 1 << 17;
    @TempDir Path dir;

    private Set<String> entries() throws IOException {
        try (var paths = Files.list(dir)) {
            return paths.map(path -> path.getFileName().toString()).collect(Collectors.toSet());
        }
    }

    @Test void saturatedCountsAndFilteringPreserveOriginalStatistics() throws IOException {
        Path output = dir.resolve("small.jf");
        try (var counter = new JellyfishCounter(dir, 3, 1)) {
            // AAA, ACA, AGA and ATA are all canonical.
            for (int i = 0; i < 256; i++) {
                counter.add(0);
                if (i < 255) counter.add(4);
                if (i < 2) counter.add(8);
                if (i < 1) counter.add(12);
            }
            var stats = counter.finish(output, 2, 1);
            assertEquals(new JellyfishCounter.Stats(514, 4, 1, 256, 1, 3, 1), stats);
            assertThrows(IllegalStateException.class, () -> counter.add(0));
            assertThrows(IllegalStateException.class, () -> counter.finish(output));
        }
        try (var db = JellyfishDatabase.open(output)) {
            db.verify();
            assertEquals(3, db.records());
            assertEquals(255, db.count(0));
            assertEquals(255, db.count(4));
            assertEquals(2, db.count(8));
            assertEquals(0, db.count(12));
        }
        assertEquals(Set.of("small.jf"), entries());
    }

    @Test void crossSpillTotalsAreCombinedBeforeApplyingTheThresholdAndWidth() throws IOException {
        Path output = dir.resolve("two-byte.jf");
        try (var counter = new JellyfishCounter(dir, 25, 1)) {
            // 65,536 copies per batch. Only the sum meets the lower limit.
            for (int i = 0; i < ONE_MIB_KEYS; i++) {
                counter.add(0);
                counter.add(4L << 20);
            }
            counter.add(12);
            var stats = counter.finish(output, 100_000, 2);
            assertEquals(new JellyfishCounter.Stats(262145, 3, 1, ONE_MIB_KEYS, 3, 2, 2), stats);
        }
        try (var db = JellyfishDatabase.open(output)) {
            db.verify();
            assertEquals(65535, db.count(0));
            assertEquals(65535, db.count(4L << 20));
            assertEquals(0, db.count(12));
        }
        assertEquals(Set.of("two-byte.jf"), entries());
    }

    @Test void moreThanOneMergePassKeepsWideKeysAndHotCounts() throws IOException {
        Path output = dir.resolve("large.jf");
        long key = 1L << 60;
        try (var counter = new JellyfishCounter(dir, 31, 1)) {
            for (int spill = 0; spill < 33; spill++) {
                for (int i = 1; i < ONE_MIB_KEYS; i++) counter.add(key);
                counter.add(spill * 4L);
            }
            var stats = counter.finish(output);
            assertEquals(new JellyfishCounter.Stats(33L * ONE_MIB_KEYS, 34, 33,
                    33L * (ONE_MIB_KEYS - 1), 33, 34, 0), stats);
        }
        try (var db = JellyfishDatabase.open(output)) {
            db.verify();
            assertEquals(34, db.records());
            assertEquals(33L * (ONE_MIB_KEYS - 1), db.count(key));
            for (int j = 0; j < 33; j++) assertEquals(1, db.count(j * 4L));
            assertEquals(0, db.count(33L * 4));
        }
        assertEquals(Set.of("large.jf"), entries());
    }

    @Test void representationIsIndependentOfInputOrderAndBufferSize() throws IOException {
        Path small = dir.resolve("small.jf"), large = dir.resolve("large.jf");
        int n = ONE_MIB_KEYS + 123;
        try (var counter = new JellyfishCounter(dir, 25, 1)) {
            for (int i = 0; i < n; i++) counter.add((i % 1021) * 4L);
            assertEquals(2, counter.finish(small).runs());
        }
        try (var counter = new JellyfishCounter(dir, 25, 2)) {
            for (int i = n - 1; i >= 0; i--) counter.add((i % 1021) * 4L);
            assertEquals(1, counter.finish(large).runs());
        }
        assertEquals(-1, Files.mismatch(small, large));
        assertEquals(Set.of("small.jf", "large.jf"), entries());
    }

    @Test void emptyOrFullyFilteredProducesNoDatabase() throws IOException {
        Path output = dir.resolve("empty.jf");
        try (var counter = new JellyfishCounter(dir, 1, 1)) {
            assertEquals(new JellyfishCounter.Stats(0, 0, 0, 0, 0, 0, 0), counter.finish(output));
        }
        try (var counter = new JellyfishCounter(dir, 1, 1)) {
            counter.add(0);
            counter.add(1);
            assertEquals(new JellyfishCounter.Stats(2, 2, 2, 1, 1, 0, 0), counter.finish(output, 2, 2));
        }
        assertTrue(entries().isEmpty());
    }

    @Test void refuseExistingOutputWithoutRemovingOtherFiles() throws IOException {
        Path output = Files.writeString(dir.resolve("old.jf"), "keep");
        try (var counter = new JellyfishCounter(dir, 25, 1)) {
            for (int i = 0; i <= ONE_MIB_KEYS; i++) counter.add(0);
            assertThrows(FileAlreadyExistsException.class, () -> counter.finish(output));
            assertEquals(Set.of("old.jf"), entries());
        }
        assertEquals("keep", Files.readString(output));
    }

    @Test void truncatedSpillFailsAndRemovesPartialDatabase() throws IOException {
        try (var counter = new JellyfishCounter(dir, 25, 1)) {
            for (int i = 0; i <= ONE_MIB_KEYS; i++) counter.add(i * 4L);
            assertEquals(1, entries().size());
            Path spill = dir.resolve(entries().iterator().next());
            try (var ch = FileChannel.open(spill, StandardOpenOption.WRITE)) {
                ch.truncate(29);
            }
            assertThrows(IOException.class, () -> counter.finish(dir.resolve("partial.jf")));
            assertTrue(entries().isEmpty());
        }
    }

    @Test void closingEarlyRemovesOnlyOwnedFiles() throws IOException {
        Path preserve = Files.writeString(dir.resolve("jf-other.run"), "other");
        try (var counter = new JellyfishCounter(dir, 2, 1)) {
            for (int i = 0; i <= ONE_MIB_KEYS; i++) counter.add(0);
            assertEquals(2, entries().size());
        }
        assertEquals(Set.of("jf-other.run"), entries());
        assertEquals("other", Files.readString(preserve));
    }

    @ParameterizedTest @ValueSource(ints = {0, 32})
    void invalidK(int k) {
        assertThrows(IllegalArgumentException.class, () -> new JellyfishCounter(dir, k, 1));
    }

    @ParameterizedTest @ValueSource(ints = {0, 1025})
    void invalidMemory(int memory) {
        assertThrows(IllegalArgumentException.class, () -> new JellyfishCounter(dir, 25, memory));
    }

    @ParameterizedTest @ValueSource(ints = {0, 5})
    void invalidCounterLength(int width) throws IOException {
        try (var counter = new JellyfishCounter(dir, 2, 1)) {
            assertThrows(IllegalArgumentException.class, () -> counter.finish(dir.resolve("x"), 1, width));
        }
        assertTrue(entries().isEmpty());
    }

    @Test void invalidLowerLimitAndPackedKeyRange() throws IOException {
        try (var counter = new JellyfishCounter(dir, 2, 1)) {
            assertThrows(IllegalArgumentException.class, () -> counter.add(-1));
            assertThrows(IllegalArgumentException.class, () -> counter.add(16));
            assertThrows(IllegalArgumentException.class, () -> counter.finish(dir.resolve("x"), 0, 2));
        }
        assertTrue(entries().isEmpty());
    }
}
