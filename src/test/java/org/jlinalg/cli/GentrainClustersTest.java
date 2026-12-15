/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.DataOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GentrainClustersTest {
    @TempDir Path dir;

    private static void integer(DataOutputStream out, int value) throws IOException {
        out.writeInt(Integer.reverseBytes(value));
    }

    private static void number(DataOutputStream out, float value) throws IOException {
        integer(out, Float.floatToRawIntBits(value));
    }

    private static void text(DataOutputStream out, String value) throws IOException {
        byte[] utf8 = value.getBytes(StandardCharsets.UTF_8);
        int length = utf8.length;
        while (length >= 128) {
            out.writeByte((length & 127) | 128);
            length >>>= 7;
        }
        out.writeByte(length);
        out.write(utf8);
    }

    private static byte[] fixture(int version, String secondMarker, boolean mismatched) throws IOException {
        return fixture(version, secondMarker, mismatched, 0.75f, 0);
    }

    private static byte[] fixture(int version, String secondMarker, boolean mismatched,
                                  float firstScore, int firstCount) throws IOException {
        var bytes = new ByteArrayOutputStream();
        try (var data = new DataOutputStream(bytes)) {
            integer(data, 3);
            for (String header : List.of("gencall", "cluster", "call", "normalization", "date")) text(data, header);
            data.writeByte(1);
            text(data, "manifest.bpm");
            integer(data, version);
            text(data, "OPA");
            integer(data, 2);
            for (int row = 0; row < 2; row++) {
                for (int genotype = 0; genotype < 3; genotype++) {
                    int i = row * 3 + genotype;
                    integer(data, i == 0 ? firstCount : i);
                }
                for (int field = 0; field < 12; field++) number(data, 100 * row + field + 0.25f);
                for (int extra = 0; extra < (version < 5 ? 2 : 15); extra++) number(data, 20 + row);
            }
            number(data, 0.125f); number(data, firstScore); number(data, 0.25f); data.writeByte(7);
            number(data, -0.0f); number(data, Float.NaN); number(data, Float.POSITIVE_INFINITY); data.writeByte(0);
            text(data, "A/G"); text(data, "");
            text(data, "rs10"); text(data, secondMarker);
            integer(data, 6143); integer(data, 9);
            for (int i = 0; i < 6; i++) {
                int n = i == 0 ? firstCount : i;
                integer(data, mismatched && i == 5 ? 0 : n);
            }
            integer(data, 123); integer(data, 456);
        }
        return bytes.toByteArray();
    }

    private Map<String,Object> read(byte[] bytes, List<String> warnings) throws Exception {
        Path file = dir.resolve("input.egt");
        Files.write(file, bytes);
        Map<String,Object> manifest = new HashMap<>();
        GentrainClusters.run(Map.of("egt", file.toString()), dir, manifest, warnings);
        return manifest;
    }

    @Test void exportsBothFittedClustersAndScoresInPhysicalOrder() throws Exception {
        String marker = "rs" + "7".repeat(130);
        var warnings = new ArrayList<String>();
        var meta = read(fixture(9, marker, false), warnings);
        var lines = Files.readAllLines(dir.resolve("clusters.tsv"));
        assertEquals(List.of(GentrainClusters.HEADER,
                "1\trs10\t6143\t0.75\t0.25\t0.125\ttrue\t20.0\t0\t9.25\t6.25\t3.25\t0.25"
                        + "\t1\t10.25\t7.25\t4.25\t1.25\t2\t11.25\t8.25\t5.25\t2.25",
                "2\t" + marker + "\t9\tNaN\tInfinity\t-0.0\tfalse\t21.0\t3\t109.25\t106.25\t103.25\t100.25"
                        + "\t4\t110.25\t107.25\t104.25\t101.25\t5\t111.25\t108.25\t105.25\t102.25"), lines);
        assertEquals(9, meta.get("egt_data_block_version"));
        assertEquals("manifest.bpm", meta.get("manifest_name"));
        assertEquals(8L, meta.get("trailing_bytes"));
        assertTrue(warnings.isEmpty());
    }

    @Test void supportsLegacyLayoutsAndKeepsRepeatedMarkerRecords() throws Exception {
        for (int version : List.of(4, 6, 7, 8)) {
            var warnings = new ArrayList<String>();
            var meta = read(fixture(version, "rs10", false), warnings);
            assertEquals(version, meta.get("egt_data_block_version"));
            assertEquals(1, warnings.size());
            var rows = Files.readAllLines(dir.resolve("clusters.tsv"));
            for (String row : rows.subList(1, 3)) {
                assertEquals("rs10", row.split("\t")[1]);
                assertEquals("0.0", row.split("\t")[7]);
            }
        }
    }

    @Test void rejectsUnsupportedTruncatedAndInconsistentModels() throws Exception {
        for (int version : List.of(0, 5, 10)) {
            assertThrows(IOException.class, () -> read(fixture(version, "rs2", false), new ArrayList<>()));
        }
        var mismatch = assertThrows(IOException.class, () -> read(fixture(9, "rs2", true), new ArrayList<>()));
        assertTrue(mismatch.getMessage().contains("rs2"));
        byte[] complete = fixture(9, "rs2", false);
        assertThrows(IOException.class, () -> read(Arrays.copyOf(complete, complete.length - 12), new ArrayList<>()));
        assertThrows(IOException.class, () -> read(fixture(9, "broken\tmarker", false), new ArrayList<>()));
        assertTrue(assertThrows(IOException.class,
                () -> read(new byte[2], new ArrayList<>())).getMessage().contains("restore"));
        byte[] badLength = {3, 0, 0, 0, -1, -1, -1, -1, 8};
        assertThrows(IOException.class, () -> read(badLength, new ArrayList<>()));
    }

    @Test void exposesStoredPrecisionAtTheInclusiveDecimalCutoff() throws Exception {
        read(fixture(9, "rs2", false, 0.7f, 0), new ArrayList<>());
        String score = Files.readAllLines(dir.resolve("clusters.tsv")).get(1).split("\t")[3];
        assertEquals((double) 0.7f, Double.parseDouble(score));
        assertTrue(new java.math.BigDecimal(score).compareTo(new java.math.BigDecimal("0.7")) < 0);
        assertEquals(0.7f, Float.parseFloat(score));
        var negative = assertThrows(IOException.class,
                () -> read(fixture(9, "rs2", false, 0.7f, -1), new ArrayList<>()));
        assertTrue(negative.getMessage().contains("Negative training count"));
    }

    @Test void exportsLiteralQuotesAsPartOfTheMarkerIdentifier() throws Exception {
        String marker="\"probe,quoted\"";
        read(fixture(9,marker,false,0.7f,0),new ArrayList<>());
        try (var input = Files.newBufferedReader(dir.resolve("clusters.tsv"));
             var table = org.apache.commons.csv.CSVFormat.TDF.parse(input)) {
            var rows = table.getRecords();
            assertEquals(3, rows.size());
            assertEquals(marker, rows.get(2).get(1));
        }
    }

    @Test void missingInputPropagatesARecoverableFileError() {
        assertThrows(NoSuchFileException.class, () -> GentrainClusters.run(
                Map.of("egt", dir.resolve("missing.egt").toString()), dir, new HashMap<>(), new ArrayList<>()));
    }
}
