/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.List;
import org.jlinalg.cli.PlinkMetaSort.Row;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PlinkMetaSortTest {
    @TempDir Path dir;

    private static Row at(String id, int chr, int pos, int study, long line) {
        return new Row(id, chr, pos, study, line, "A", "T", 0.23, 0.04);
    }

    private List<Row> sorted(List<Row> input, int chunk, boolean mapped) throws IOException {
        List<Row> output = new ArrayList<>();
        try (var sorter = new PlinkMetaSort(dir, chunk, mapped)) {
            for (Row row : input) sorter.add(row);
            sorter.finish(output::add);
        }
        emptyDirectory();
        return output;
    }

    private void emptyDirectory() throws IOException {
        try (var files = Files.list(dir)) {
            assertEquals(List.of(), files.toList(), "Leaked PLINK sort files");
        }
    }

    @Test void mappedNumericCoordinatesPrecedeLexicalIdStudyAndLongLine() throws IOException {
        Row a = at("rs2", 2, 9, 0, 1);
        Row b = at("RS20", 2, 10, 0, 1);
        Row c = at("rs10", 2, 10, 1, 4);
        Row d = at("rs10", 2, 10, 1, (1L << 34) + 1);
        Row e = at("rs10", 2, 10, 2, 1);
        Row f = at("rs2", 2, 10, 1, 2);
        Row g = at("RS20", 10, 1, 0, 1);
        var input = List.of(f, g, b, e, d, c, a);
        for (int chunk : List.of(1, 2, 7, 100))
            assertEquals(List.of(a, b, c, d, e, f, g), sorted(input, chunk, true));
    }

    @Test void idOnlyIgnoresCoordinatesEvenWhenIdsCollide() throws IOException {
        Row first = at("rs10", 22, 908, 0, 50);
        Row second = at("rs10", 1, 9, 0, 50);
        Row third = at("rs10", 1, 3, 1, 1);
        Row last = at("rs2", 1, 2, 0, 1);
        assertEquals(List.of(first, second, third, last),
                sorted(List.of(last, first, third, second), 1, false));
    }

    @Test void multipleMergesPreserveEqualKeysAndEveryPayloadBit() throws IOException {
        var input = new ArrayList<Row>();
        for (int i = 0; i < 223; i++) {
            String id = switch (i % 5) {
                case 0 -> "z".repeat(1024);
                case 1 -> "RS3";
                default -> "rs3";
            };
            input.add(new Row(id, 1, 12, 0, 4, i == 0 ? "A".repeat(1024) : "G",
                    i % 2 == 0 ? "" : "C", i == 0 ? -0.0 : i + 0.01,
                    i == 1 ? Double.MIN_VALUE : Double.MAX_VALUE));
        }
        var expected = new ArrayList<>(input);
        expected.sort(Comparator.comparing(Row::id));
        assertEquals(expected, sorted(input, 3, true));
        assertEquals(expected, sorted(input, 5, false));
    }

    @Test void interruptedSinkClosesReadersAndRemovesOnlyOwnedFiles() throws IOException {
        Path sibling = Files.writeString(dir.resolve("prior.tsv"), "preserve");
        var failure = new IOException("output full");
        try (var sorter = new PlinkMetaSort(dir, 1, true)) {
            for (int i = 0; i < 41; i++) sorter.add(at("v", 1, 1, 1, i));
            List<Row> accepted = new ArrayList<>();
            assertSame(failure, assertThrows(IOException.class, () -> sorter.finish(row -> {
                if (row.line() == 5) throw failure;
                accepted.add(row);
            })));
            assertEquals(5, accepted.size());
            assertThrows(IllegalStateException.class, () -> sorter.finish(accepted::add));
        }
        assertEquals("preserve", Files.readString(sibling));
        try (var files = Files.list(dir)) {
            assertEquals(List.of(sibling), files.toList());
        }
    }

    @Test void abandonedRunAndRepeatedCloseLeaveNoScratch() throws IOException {
        PlinkMetaSort sorter = new PlinkMetaSort(dir, 2, false);
        try (sorter) {
            for (int i = 0; i < 17; i++) sorter.add(at("r", 1, 1, 0, i));
        }
        sorter.close();
        assertThrows(IllegalStateException.class, () -> sorter.add(at("r", 1, 1, 0, 9)));
        emptyDirectory();
    }

    @Test void emptyInputAndInvalidChunkLimits() throws IOException {
        assertThrows(IllegalArgumentException.class, () -> new PlinkMetaSort(dir, 0, true));
        assertThrows(IllegalArgumentException.class, () -> new PlinkMetaSort(dir, -1, false));
        assertTrue(sorted(List.of(), 1, false).isEmpty());
        emptyDirectory();
    }
}
