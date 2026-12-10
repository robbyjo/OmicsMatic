/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import org.jlinalg.pipeline.BgenVariantSource;
import org.jlinalg.pipeline.VariantRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.*;
import java.nio.file.*;
import java.sql.DriverManager;
import java.util.*;

class BgenWriterNativeTest {
    @TempDir Path dir;

    private Path file(String n, String s) throws IOException {
        return Files.writeString(dir.resolve(n), s);
    }

    private static int run(String... rest) {
        var argv = new ArrayList<>(List.of("bgen-writer"));
        argv.addAll(List.of(rest));
        return JLinAlgCli.run(argv.toArray(String[]::new), System.out, System.err);
    }

    private static List<VariantRecord> read(Path dir) throws IOException {
        try (var input = new BgenVariantSource(dir.resolve("data.bgen")).open(null)) {
            var records = input.read(100).variants();
            assertNull(input.read(1));
            return records;
        }
    }

    @Test
    void continuousBitPackingIncludesAllMissingSlotsAndUnsigned32() throws Exception {
        for (int bits = 1; bits <= 32; bits++) {
            var block = new BgenLayout2.Block(3, bits, false);
            block.add(0.25, 0.5, 0.25);
            block.add(Double.NaN, Double.NaN, Double.NaN);
            block.add(1, 0, 0);
            long scale = (1L << bits) - 1;
            long[] expected = {Math.round(0.25 * scale), Math.round(0.5 * scale), 0, 0, scale, 0};
            assertEquals(130, block.raw[9] & 255);
            for (int i = 0; i < expected.length; i++) {
                long result = 0;
                for (int b = 0; b < bits; b++) {
                    int k = i * bits + b;
                    result |= (long) ((block.raw[13 + k / 8] >>> (k % 8)) & 1) << b;
                }
                assertEquals(expected[i], result, "bits=" + bits + " field=" + i);
            }
        }
    }

    @Test
    void repeatsAndAllCompressionsRoundTripThroughExistingPipelineAndBgi() throws Exception {
        var samples = file("samples", "sample_id\nβ1\nB\nC\n");
        var vars =
                file(
                        "variants",
                        "variant_id\trsid\tchromosome\tposition\tallele1\tallele2\n"
                            + "v\trs1\tchr1\t120\tA\tAC\n"
                            + "w\trs1\tchrX\t250\tG\tC\n");
        var probs =
                file(
                        "probs",
                        "variant_id\tsample_id\tp11\tp12\tp22\n"
                            + "v\tβ1\t.125\t.375\t.5\n"
                            + "v\tB\tNA\tNA\tNA\n"
                            + "v\tC\t0\t0\t1\n"
                            + "w\tβ1\t0\t1\t0\n"
                            + "w\tB\t1\t0\t0\n"
                            + "w\tC\t0\t0\t1\n");
        for (String compression : List.of("none", "zlib", "zstd")) {
            var dest = dir.resolve(compression);
            assertEquals(
                    0,
                    run(
                            "write",
                            "--samples",
                            samples.toString(),
                            "--variants",
                            vars.toString(),
                            "--probabilities",
                            probs.toString(),
                            "--bits",
                            "7",
                            "--compression",
                            compression,
                            "--out",
                            dest.toString()));
            assertEquals(
                    List.of("β1", "B", "C"),
                    new BgenVariantSource(dest.resolve("data.bgen")).metadata().sampleIds());
            var records = read(dest);
            assertEquals(2, records.size());
            assertEquals("AC", records.get(0).alternateAllele());
            assertArrayEquals(
                    new double[] {(2 * (127 - 16 - 48) + 48) / 127.0, Double.NaN, 2},
                    records.get(0).dosages(),
                    1e-12);
            assertArrayEquals(new double[] {1, 0, 2}, records.get(1).dosages());
            try (var db =
                            DriverManager.getConnection(
                                    "jdbc:sqlite:" + dest.resolve("data.bgen.bgi"));
                    var q = db.createStatement();
                    var rows =
                            q.executeQuery(
                                    "SELECT file_start_position,size_in_bytes FROM Variant ORDER BY"
                                        + " file_start_position")) {
                assertTrue(rows.next());
                long end = rows.getLong(1) + rows.getLong(2);
                assertTrue(rows.next());
                assertEquals(end, rows.getLong(1));
                assertEquals(Files.size(dest.resolve("data.bgen")), end + rows.getLong(2));
                assertFalse(rows.next());
            }
        }
    }

    @Test
    void halfGridOverflowReportsRemedyAndSimplexGivesValidMass() throws Exception {
        var bad = new BgenLayout2.Block(1, 8, false);
        assertTrue(
                assertThrows(IOException.class, () -> bad.add(.5, .5, 0))
                        .getMessage()
                        .contains("simplex"));
        var good = new BgenLayout2.Block(1, 8, true);
        good.add(.5, .5, 0);
        assertEquals(128, good.raw[11] & 255);
        assertEquals(127, good.raw[12] & 255);
        assertThrows(
                IOException.class,
                () -> new BgenLayout2.Block(1, 8, false).add(Double.NaN, 0, Double.NaN));
        assertThrows(IOException.class, () -> new BgenLayout2.Block(1, 8, false).add(.2, .2, .2));
    }

    private Path geneTable() throws IOException {
        return file(
                "genes",
                "gene_id\tensembl_id\tchromosome\tstart\tend\n"
                    + "2\tENSG2.3\tchr7\t199\t430\n"
                    + "1\tENSG1.1\tX\t900\t910\n");
    }

    @Test
    void studyEncodingUsesFirstAlleleDosageGeneLengthAndBurdenAxis() throws Exception {
        var genes = geneTable();
        var matrix = file("scores", "sample_id\t2\t1\nS2\t0\t1\nS1\t0.5\t0.25\n");
        var d = dir.resolve("result");
        assertEquals(
                0,
                run(
                        "impairment",
                        "--scores",
                        matrix.toString(),
                        "--genes",
                        genes.toString(),
                        "--out",
                        d.toString()));
        assertEquals(
                List.of("ID_1 ID_2", "0 0", "S2 S2", "S1 S1"),
                Files.readAllLines(d.resolve("data.sample")));
        var v = read(d);
        assertEquals("pseudovariant_gene_ENSG2.3", v.get(0).id());
        assertEquals(231, v.get(0).position());
        assertEquals(10, v.get(1).position());
        assertEquals("A", v.get(0).referenceAllele());
        assertEquals("C", v.get(0).alternateAllele());
        assertArrayEquals(new double[] {2, 2 * 32767 / 65535.0}, v.get(0).dosages(), 1e-12);
        assertArrayEquals(
                new double[] {0, 2 * (65535 - 16384) / 65535.0}, v.get(1).dosages(), 1e-12);
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("first-allele A"));
    }

    @Test
    void longSourceRepeatDefaultsToLastAndMeanUsesRepeatedColumns() throws Exception {
        var genes = geneTable();
        var scores =
                file(
                        "burdens",
                        "sample_id\tgene_id\trepeat_0\trepeat_1\tmean\n"
                            + "S2\t2\t0\t1\t0\n"
                            + "S2\t1\t1\t0\t0\n");
        var d = dir.resolve("last");
        var mean = dir.resolve("mean");
        assertEquals(
                0,
                run(
                        "impairment",
                        "--burdens",
                        scores.toString(),
                        "--genes",
                        genes.toString(),
                        "--out",
                        d.toString()));
        assertEquals(0, read(d).get(0).dosages()[0]);
        assertEquals(
                0,
                run(
                        "impairment",
                        "--burdens",
                        scores.toString(),
                        "--genes",
                        genes.toString(),
                        "--average-repeats",
                        "true",
                        "--out",
                        mean.toString()));
        assertEquals(2 * 32767 / 65535.0, read(mean).get(0).dosages()[0], 1e-12);
    }

    @Test
    void missingOrDisorderedScoresPublishOnlyActionableFailure() throws Exception {
        var genes = geneTable();
        for (String[] value :
                new String[][] {
                    {"missing", "sample_id\t2\t1\na\tNA\t0\n"},
                    {"order", "sample_id\t1\t2\na\t0\t0\n"}
                }) {
            var d = dir.resolve("bad-" + value[0]);
            var scores = file(value[0], value[1]);
            assertEquals(
                    2,
                    run(
                            "impairment",
                            "--scores",
                            scores.toString(),
                            "--genes",
                            genes.toString(),
                            "--out",
                            d.toString()));
            assertTrue(Files.isRegularFile(d.resolve("WARNINGS.md")));
            assertFalse(Files.exists(d.resolve("data.bgen")));
            assertFalse(Files.exists(d.resolve("data.bgen.bgi")));
        }
    }
}
