/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LoupeAnnotationsTest {
    @TempDir Path dir;
    private final Map<String, Object> meta = new HashMap<>();

    @Test void reordersEachTableWithoutConvertingLabelsOrCoordinates() throws IOException {
        Path clusters = dir.resolve("groups.tsv.gz");
        try (var out = VisiumInputs.zipped(clusters)) {
            out.write("barcode\tCell type\tgraph_0.5\r\n02\tNA\t-3\r\n01\tβ cells\t001\r\n");
        }
        String header = "barcode\tUMAP_1\tUMAP_2\tRNA tSNE_1\tRNA tSNE_2\n";
        String first = "01\t-0.00\t+2.0\t.51\t2.0E-03\n";
        String second = "02\t-3\t4.\t0\t12e+1\n";
        Path coords = Files.writeString(dir.resolve("coords.tsv"), header + first + second);
        meta.put("cells", 2);
        LoupeAnnotations.prepare(clusters, coords, List.of("01", "02"), dir, meta);

        assertEquals("barcode\tCell type\tgraph_0.5\n01\tβ cells\t001\n02\tNA\t-3\n",
                Files.readString(dir.resolve("clusters.tsv")));
        assertEquals(header + first + second, Files.readString(dir.resolve("projections.tsv")));
        assertEquals(Map.of("cells", 2, "clusters", 2, "projections", 2), meta);
    }

    @Test void projectionsAloneCanBeCompressedAndOutOfOrder() throws IOException {
        Path path = dir.resolve("coords.gz");
        try (var out = VisiumInputs.zipped(path)) {
            out.write("barcode\tX_1\tX_2\nb\t1\t2\na\t3\t4");
        }
        LoupeAnnotations.prepare(null, path, List.of("a", "b"), dir, meta);
        assertEquals("barcode\tX_1\tX_2\na\t3\t4\nb\t1\t2\n", Files.readString(dir.resolve("projections.tsv")));
        assertEquals(Map.of("clusters", 0, "projections", 1), meta);
        assertFalse(Files.exists(dir.resolve("clusters.tsv")));
    }

    @Test void optionalTablesAreOmittedAndCountsAreReset() throws IOException {
        meta.put("clusters", 3);
        meta.put("projections", 7);
        LoupeAnnotations.prepare(null, null, List.of("a"), dir, meta);
        assertEquals(Map.of("clusters", 0, "projections", 0), meta);
        assertFalse(Files.exists(dir.resolve("clusters.tsv")));
        assertFalse(Files.exists(dir.resolve("projections.tsv")));
        Path path = Files.writeString(dir.resolve("input"), "barcode\tgroup\na\t0\n");
        LoupeAnnotations.prepare(path, null, List.of("a"), dir, meta);
        assertEquals(Map.of("clusters", 1, "projections", 0), meta);
        assertEquals(Files.readString(path), Files.readString(dir.resolve("clusters.tsv")));
        assertFalse(Files.exists(dir.resolve("projections.tsv")));
    }

    @Test void rejectsDuplicateMissingExtraOrNonrectangularRowsInEitherTable() throws IOException {
        for (boolean projection : List.of(false, true)) {
            String header = projection ? "barcode\tX_1\tX_2\n" : "barcode\tgroup\tlabel\n";
            String a = "a\t1\t2\n";
            String b = "b\t3\t4\n";
            String c = "c\t5\t6\n";
            for (String body : List.of(a, a + a, a + c, a + b + c, a + "b\t3\n",
                    a + "b\t3\t4\t5\n", a + b + "\n", a + "\t3\t4\n")) {
                reject(header + body, projection, List.of("a", "b"));
            }
            reject(header + a + a, projection, List.of("a", "a"));
        }
    }

    @Test void rejectsMalformedHeadersEvenWithCompleteDataRows() throws IOException {
        reject("", false, List.of("a"));
        for (String header : List.of("Barcode\tgroup", "barcode", "barcode\t", "barcode\tname\tname",
                "barcode\tbarcode", "barcode\t name", "barcode\tgroup ", "barcode\tbad\u0007name")) {
            rejectHeader(header, false);
        }
        for (String header : List.of("barcode", "barcode\tX_1", "barcode\tX_2\tX_1",
                "barcode\tX_1\tY_2", "barcode\tX_1\tx_2", "barcode\t_1\t_2", "barcode\tX _1\tX _2",
                "barcode\tX_1\tX_2\tX_1\tX_2", "barcode\tX_1\tX_2\tx_1\tx_2",
                "barcode\tbarcode_1\tbarcode_2", "barcode\tX_1\tX_2\tX_1_1\tX_1_2")) {
            rejectHeader(header, true);
        }
    }

    @Test void rejectsBlankPaddedOrControlContainingLabelsAndInvalidUtf8() throws IOException {
        for (String label : List.of("", " ", " T cells", "T cells ", "\u00a0B", "a\u0000b", "x\u007fy", "a\u2028b")) {
            reject("barcode\tgroup\na\t" + label + "\n", false, List.of("a"));
        }
        Path input = Files.write(dir.resolve("bad-input"), new byte[] {(byte) 0xc3, 0x28});
        assertThrows(IOException.class, () -> LoupeAnnotations.prepare(input, null, List.of("a"), dir, meta));
        assertFalse(Files.exists(dir.resolve("clusters.tsv")));
    }

    @Test void invalidSecondTableDoesNotPublishTheFirst() throws IOException {
        Path groups = Files.writeString(dir.resolve("groups"), "barcode\tgroup\na\tNA\n");
        for (String value : List.of("", "NA", "NaN", "Infinity", "-Infinity", "1e309", "0x1p2", "1f", "+", "1.2.3", " 2")) {
            Path coords = Files.writeString(dir.resolve("coords"), "barcode\tU_1\tU_2\na\t0\t" + value + "\n");
            assertThrows(IOException.class, () -> LoupeAnnotations.prepare(groups, coords, List.of("a"), dir, meta), value);
            assertFalse(Files.exists(dir.resolve("clusters.tsv")));
            assertFalse(Files.exists(dir.resolve("projections.tsv")));
            assertTrue(meta.isEmpty());
        }
    }

    private void rejectHeader(String header, boolean projection) throws IOException {
        String row = "a" + "\t1".repeat(header.split("\t", -1).length - 1);
        reject(header + "\n" + row + "\n", projection, List.of("a"));
    }

    private void reject(String text, boolean projection, List<String> barcodes) throws IOException {
        Path path = Files.writeString(dir.resolve("input"), text);
        assertThrows(IOException.class, () -> LoupeAnnotations.prepare(
                projection ? null : path, projection ? path : null, barcodes, dir, meta), text);
        assertFalse(Files.exists(dir.resolve("clusters.tsv")));
        assertFalse(Files.exists(dir.resolve("projections.tsv")));
        assertTrue(meta.isEmpty());
    }
}
