/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;

class Sce2gCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream terminal = new ByteArrayOutputStream();
    private static final String HEADER =
            "CellType\tgene_id\tnumTSSEnhGene\tnormalizedATAC_prom\tnumNearbyEnhancers"
                + "\tubiqExpressed\tnumCandidateEnhGene\tARC.E2G.Score\tABC.Score"
                + "\tRNA_pseudobulkTPM\n";
    private static final String MIDDLE = "1\t0.25\t3\t0\t2\t.123\t.123";
    private static final String LOW = "-12\t1.5\t5\t1\t3\t.8\t.8";
    private static final String HIGH = "0\t0\t0\t0\t0\t0\t0";

    private Path feature(String name, String value) throws IOException {
        Path f = dir.resolve(name);
        if (name.endsWith(".gz"))
            try (var w = new GZIPOutputStream(Files.newOutputStream(f))) {
                w.write(value.getBytes(StandardCharsets.UTF_8));
            }
        else Files.writeString(f, value);
        return f;
    }

    private int run(Path input, String name, String model, String... options) {
        var a =
                new ArrayList<>(
                        List.of(
                                "sce2g",
                                "score",
                                "--features",
                                input.toString(),
                                "--out",
                                dir.resolve(name).toString(),
                                "--model",
                                model));
        Collections.addAll(a, options);
        terminal.reset();
        try (var out = new PrintStream(terminal, true, StandardCharsets.UTF_8)) {
            return JLinAlgCli.run(a.toArray(String[]::new), out, out);
        }
    }

    private List<String[]> scores(String name) throws IOException {
        try (var rd =
                new BufferedReader(
                        new InputStreamReader(
                                new GZIPInputStream(
                                        Files.newInputStream(
                                                dir.resolve(name + "/results/scores.tsv.gz"))),
                                StandardCharsets.UTF_8))) {
            return rd.lines().map(line -> line.split("\t", -1)).toList();
        }
    }

    @Test
    void releasedModelsHaveTheExpectedRawProbabilitiesAndCurves() throws Exception {
        for (String name : List.of("atac", "multiome")) {
            var model = Sce2gModel.load(name, new HashMap<>());
            boolean multi = name.equals("multiome");
            assertEquals(
                    multi ? .8794380929480087 : .955437894763683,
                    model.probability(new double[] {1, .25, 3, 0, 2, .123}, .01),
                    1e-14);
            assertEquals(
                    multi ? .0020075710860101496 : .0017225144705112496,
                    model.interpolate(.5),
                    1e-17);
            assertEquals(multi ? .9999966475245672 : .998401570068304, model.interpolate(1), 1e-15);
        }
    }

    @Test
    void groupedNativePreservesInputOrderTiesAndInclusiveExpressionThreshold() throws Exception {
        var p =
                feature(
                        "f.tsv.gz",
                        HEADER
                                + "B\t001\t"
                                + MIDDLE
                                + "\t1\nA\t004\t"
                                + HIGH
                                + "\t1\n"
                                + "B\t002\t"
                                + MIDDLE
                                + "\t0.9999\nB\t003\t"
                                + LOW
                                + "\t4\n");
        assertEquals(
                0,
                run(
                        p,
                        "out",
                        "multiome",
                        "--cell-type-column",
                        "CellType",
                        "--id-columns",
                        "CellType,gene_id"),
                terminal.toString());
        var row = scores("out");
        assertArrayEquals(
                new String[] {
                    "input_row",
                    "CellType",
                    "gene_id",
                    "E2G.Score",
                    "E2G.Score.qnorm",
                    "E2G.Score.qnorm.ignoreTPM"
                },
                row.get(0));
        assertEquals("001", row.get(1)[2]);
        assertEquals(.0050400266780831985, Double.parseDouble(row.get(1)[4]), 1e-16);
        assertEquals("", row.get(2)[4]);
        assertEquals("", row.get(2)[5]);
        assertEquals(0, Double.parseDouble(row.get(3)[4]));
        assertEquals(row.get(1)[4], row.get(3)[5]);
        assertEquals("4", row.get(4)[0]);
        assertEquals(2.5515034607703614e-05, Double.parseDouble(row.get(4)[4]), 1e-18);
        assertTrue(terminal.toString().contains("single-row"));
    }

    @Test
    void pooledDefaultsAndMissingNonfiniteValuesFollowOriginal() throws Exception {
        var p =
                feature(
                        "f",
                        HEADER
                                + "A\t0\tNA\t-InF\tNaN\t0\tInf\t\t+inf\t-Inf\nB\t1\t"
                                + HIGH
                                + "\t1\n");
        assertEquals(0, run(p, "atac", "atac"), terminal.toString());
        var a = scores("atac");
        assertArrayEquals(new String[] {"input_row", "E2G.Score", "E2G.Score.qnorm"}, a.get(0));
        assertEquals(a.get(1)[1], a.get(2)[1]);
        assertEquals(.0017225144705112496, Double.parseDouble(a.get(1)[2]), 1e-16);
        assertTrue(terminal.toString().contains("--cell-type-column CellType"));
        assertEquals(0, run(p, "multi", "multiome"), terminal.toString());
        assertEquals("0.0", scores("multi").get(1)[2]);
        assertTrue(terminal.toString().contains("with zero"));
    }

    @Test
    void numericOverridesAndBooleanExpressionMatchTheOriginal() throws Exception {
        String line = "1\t1\t1\t1\t1\t1\t1";
        Path input = feature("finite.tsv", HEADER + "A\ta\t" + line + "\tTrue\nA\tb\t" + line + "\tFalse\n");
        assertEquals(0, run(input, "zero", "multiome", "--epsilon", "0"), terminal.toString());
        assertEquals(0.9019863312623243, Double.parseDouble(scores("zero").get(1)[1]), 1e-15);
        assertEquals(0, Double.parseDouble(scores("zero").get(2)[2]));
        assertEquals(0, run(input, "negative", "multiome", "--epsilon", "-0.25", "--tpm-threshold", "-1"), terminal.toString());
        assertEquals(0.9090051027425577, Double.parseDouble(scores("negative").get(1)[1]), 1e-15);
        assertEquals(scores("negative").get(1)[2], scores("negative").get(2)[2]);
        Path invalid = feature("invalid-domain.tsv", HEADER + "A\ta\t" + HIGH + "\t1\n");
        assertEquals(2, run(invalid, "domain", "multiome", "--epsilon", "0"));
        assertTrue(terminal.toString().contains("--epsilon"));
        assertFalse(Files.exists(dir.resolve("domain/results")));
    }

    @Test
    void absentTpmAndBooleanColumns() throws Exception {
        String noTpm = HEADER.substring(0, HEADER.indexOf("\tRNA_pseudobulkTPM")) + "\n";
        var p =
                feature(
                        "f",
                        noTpm + "X\t1\t2\t1\t1\tTRUE\t1\t1\t1\nX\t2\t2\t1\t1\tFALSE\t1\t1\t1\n");
        assertEquals(0, run(p, "out", "multiome"), terminal.toString());
        assertEquals(3, scores("out").get(0).length);
        assertTrue(terminal.toString().contains("unfiltered"));
    }

    @Test
    void rejectsInvalidNumericsMixedTypesAndIdentifierCollisions() throws Exception {
        var p =
                feature(
                        "f",
                        HEADER + "A\ta\t" + MIDDLE + "\t1\nA\tb\t1\t.2\t5\tTrue\t2\t.2\t.2\t1\n");
        assertEquals(2, run(p, "types", "multiome"));
        assertTrue(terminal.toString().contains("Boolean"));
        var bad = feature("bad", HEADER + "X\t1\tjunk\t0\t0\t0\t0\t0\t0\t1\n");
        assertEquals(2, run(bad, "invalid", "multiome"));
        assertTrue(terminal.toString().contains("numTSSEnhGene"));
        assertFalse(Files.exists(dir.resolve("invalid/results")));
        var none = feature("none", HEADER + "X\t1\tNone\t0\t0\t0\t0\t0\t0\t1\n");
        assertEquals(2, run(none, "none-invalid", "multiome"));
        assertTrue(terminal.toString().contains("numTSSEnhGene"));
        assertEquals(2, run(p, "collision", "multiome", "--id-columns", "input_row"));
    }

    @Test
    void skipsMissingInputsAndRejectsUnpinnedBundlesWithoutChangingExistingResults()
            throws Exception {
        assertEquals(3, run(dir.resolve("missing"), "skip", "atac"));
        Path f = feature("f", HEADER + "A\ta\t" + MIDDLE + "\t1\n");
        Path m = Files.createDirectory(dir.resolve("model"));
        Files.writeString(m.resolve("model.json"), "{}");
        assertEquals(2, run(f, "untrusted", m.toString()));
        assertFalse(Files.exists(dir.resolve("untrusted/results")));
        Files.createDirectory(dir.resolve("existing"));
        Files.writeString(dir.resolve("existing/keep"), "original");
        assertEquals(2, run(f, "existing", "atac"));
        assertEquals("original", Files.readString(dir.resolve("existing/keep")));
    }

    @Test
    void multipleMergeRoundsAndInMemoryRanksAreBitIdentical() throws Exception {
        Path raw = dir.resolve("raw"), ram = dir.resolve("ram"), disk = dir.resolve("disk");
        try (var out = new DataOutputStream(Files.newOutputStream(raw))) {
            for (int i = 0; i < 1207; i++) out.writeDouble(((i * 37) % 143) / 143.0);
        }
        var model = Sce2gModel.load("multiome", new HashMap<>());
        assertFalse(Sce2gRanks.normalize(raw, ram, 1207, 2000, dir, model));
        assertTrue(Sce2gRanks.normalize(raw, disk, 1207, 32, dir, model));
        assertEquals(-1, Files.mismatch(ram, disk));
        assertEquals(0., Sce2gRanks.quantile(0, 1, i -> 0));
        assertTrue(Double.isNaN(Sce2gRanks.quantile(.1, 1, i -> .1)));
    }
}
