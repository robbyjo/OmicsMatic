/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class TskitTreeSequenceTest {
    @TempDir Path tmp;
    // tskit 1.0.0 TableCollection.tree_sequence().dump(). Node 4 is an internal sample.
    // Expected calls were decoded using ts.variants(isolated_as_missing=False).
    private static final int[][] GENOTYPES = {
        {0, 0, 0, 0, 0}, {0, 2, 2, 3, 2}, {0, 0, 0, 0, 0}, {2, 1, 0, 1, 1},
        {0, 0, 0, 0, 0}, {0, 1, 1, 0, 1}
    };
    private static final int[] ALLELES = {1, 4, 1, 3, 2, 2};
    private static final double[] POSITIONS = {0, 2, 4, 5, 7, 8};

    private Path fixture() throws Exception {
        return Path.of(TskitTreeSequenceTest.class.getResource("/tskit/allele-counts.trees").toURI());
    }

    private void verify(Path input, int[][] groups) throws Exception {
        try (TskitTreeSequence ts = TskitTreeSequence.open(input)) {
            assertEquals(10.0, ts.sequenceLength());
            int[] samples = ts.sampleNodes();
            assertArrayEquals(new int[]{0, 1, 2, 3, 4}, samples);
            samples[0] = 99;
            assertEquals(0, ts.sampleNodes()[0]);
            List<int[][]> matrices = new ArrayList<>();
            ts.forEachSite(groups, (pos, counts) -> {
                assertEquals(POSITIONS[matrices.size()], pos);
                matrices.add(counts);
            });
            assertEquals(GENOTYPES.length, matrices.size());
            for (int s = 0; s < GENOTYPES.length; s++) {
                int[][] expected = new int[ALLELES[s]][groups.length];
                for (int g = 0; g < groups.length; g++) {
                    for (int sample : groups[g]) expected[GENOTYPES[s][sample]][g]++;
                }
                assertTrue(Arrays.deepEquals(expected, matrices.get(s)), "allele counts at site " + s);
            }
        }
    }

    @Test void officialCountsAcrossBreakpointsForOverlappingGroupsAndIsolatedSamples() throws Exception {
        verify(fixture(), new int[][]{{0, 2}, {1, 3, 4}, {3, 0, 4}});
    }

    @Test void rebuildsMissingIndexesAndReportsUnobservedStates() throws Exception {
        byte[] bytes = Files.readAllBytes(fixture());
        ByteBuffer store = ByteBuffer.wrap(bytes).order(ByteOrder.LITTLE_ENDIAN);
        for (String key : List.of("indexes/edge_insertion_order", "indexes/edge_removal_order")) {
            long keyStart = store.getLong(descriptor(store, key) + 8);
            bytes[(int) keyStart] = 'j';
        }
        Path local = Files.write(tmp.resolve("unindexed.trees"), bytes);
        verify(local, new int[][]{{4}, {3}});
    }

    @Test void rejectsInvalidSampleSetsAndPropagatesCallbackFailure() throws Exception {
        try (var ts = TskitTreeSequence.open(fixture())) {
            for (int[][] bad : List.of(new int[][]{{}}, new int[][]{{1, 1}}, new int[][]{{5}}, new int[][]{{-1}})) {
                assertThrows(IOException.class, () -> ts.forEachSite(bad, (p, c) -> {}));
            }
            IOException interrupted = new IOException("consumer stopped");
            assertSame(interrupted, assertThrows(IOException.class, () ->
                    ts.forEachSite(new int[][]{{0}}, (p, c) -> { throw interrupted; })));
        }
    }

    @Test void rejectsBrokenBoundsOffsetsAndEdgeIndexes() throws Exception {
        byte[] original = Files.readAllBytes(fixture());
        Path broken = tmp.resolve("broken.trees");
        Files.write(broken, Arrays.copyOf(original, original.length - 1));
        assertThrows(IOException.class, () -> TskitTreeSequence.open(broken));
        for (String key : List.of("sites/ancestral_state_offset", "indexes/edge_removal_order",
                "mutations/parent", "format/version")) {
            byte[] changed = original.clone();
            ByteBuffer store = ByteBuffer.wrap(changed).order(ByteOrder.LITTLE_ENDIAN);
            int start = (int) store.getLong(descriptor(store, key) + 24);
            store.putInt(start, -5);
            Files.write(broken, changed);
            assertThrows(IOException.class, () -> TskitTreeSequence.open(broken), key);
        }
        ByteBuffer store = ByteBuffer.wrap(original).order(ByteOrder.LITTLE_ENDIAN);
        store.putLong(descriptor(store, "sites/ancestral_state") + 32, Long.MAX_VALUE);
        Files.write(broken, original);
        assertThrows(IOException.class, () -> TskitTreeSequence.open(broken));
    }

    private static int descriptor(ByteBuffer store, String name) {
        for (int i = 0; i < store.getInt(12); i++) {
            int offset = 64 + 64 * i;
            int key = (int) store.getLong(offset + 8), len = (int) store.getLong(offset + 16);
            if (name.equals(new String(store.array(), key, len, StandardCharsets.UTF_8))) return offset;
        }
        throw new AssertionError("missing fixture key " + name);
    }
}
