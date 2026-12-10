/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import org.jlinalg.mr.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.*;
import java.nio.file.*;
import java.util.*;

class MendelianRandomizationNativeTest {
    @TempDir Path root;

    @Test
    void emptyLdHeaderNamesTheMissingInput() throws IOException {
        Path input = root.resolve("stats.tsv");
        Files.writeString(
                input,
                "variant_id\tbeta_exposure\tse_exposure\tbeta_outcome\tse_outcome\n"
                    + "a\t1\t0.2\t2\t0.1\n");
        Path ld = Files.createFile(root.resolve("empty-ld.tsv"));
        IOException error =
                assertThrows(IOException.class, () -> MendelianRandomizationData.read(input, ld));
        assertTrue(error.getMessage().contains("variant_id"));
        assertTrue(error.getMessage().contains("empty-ld.tsv"));
    }

    private HarmonizedInstrument v(String id, double x, double sx, double y, double sy) {
        return new HarmonizedInstrument(
                id, "A", "G", x, sx, y, sy, Double.NaN, Double.NaN, false, false);
    }

    private static int invoke(String op, String... args) {
        try (var s = new PrintStream(OutputStream.nullOutputStream())) {
            return MendelianRandomizationNative.run(op, args, s, s);
        }
    }

    @Test
    void rawRseAndDefaultModel() {
        var d = List.of(v("a", 1, .2, .3, 1), v("b", -2, .4, -.61, 1), v("c", 3, .5, 1, 1));
        var fixed = PackageMrRegression.ivw(d, null, "default", "normal", .05);
        var random = PackageMrRegression.ivw(d, null, "random", "normal", .05);
        assertEquals("fixed", fixed.model());
        assertTrue(fixed.rse() < .1);
        assertEquals((.3 + 1.22 + 3) / 14, fixed.effect().estimate(), 1e-14);
        assertEquals(1 / Math.sqrt(14), random.effect().standardError(), 1e-14);
        assertEquals(fixed.effect().standardError(), random.effect().standardError());
        assertEquals((25 + 25 + 36) / 3d, fixed.strength(), 1e-13);
        var four = new ArrayList<>(d);
        four.add(v("d", 0, .2, 4, 1));
        assertEquals(
                "random", PackageMrRegression.ivw(four, null, "default", "normal", .05).model());
        assertTrue(
                PackageMrRegression.ivw(four, null, "random", "t-dist", .05).effect().upper()
                        > PackageMrRegression.ivw(four, null, "random", "normal", .05)
                                .effect()
                                .upper());
    }

    @Test
    void singleVariantUsesNormalPAndUnavailableStudentInterval() {
        var r =
                PackageMrRegression.ivw(
                        List.of(v("a", -.4, .1, .2, .2)), null, "default", "t-dist", .05);
        assertEquals(-.5, r.effect().estimate());
        assertEquals(.5, r.effect().standardError());
        assertEquals(1, r.rse());
        assertEquals(.317310507862914, r.effect().pValue(), 1e-13);
        assertTrue(Double.isNaN(r.effect().lower()));
        assertTrue(Double.isNaN(r.q()));
        assertEquals(16, r.strength());
    }

    @Test
    void signedLdStrengthRespectsJointAlleleFlip() {
        var a = List.of(v("a", 1, .5, .5, 1), v("b", 2, .4, 3, 3), v("c", .3, .1, .05, .2));
        var b = List.of(a.get(0), v("b", -2, .4, -3, 3), a.get(2));
        var r = new double[][] {{1, .3, -.1}, {.3, 1, .2}, {-.1, .2, 1}};
        var s = new double[][] {{1, -.3, -.1}, {-.3, 1, -.2}, {-.1, -.2, 1}};
        var f = PackageMrRegression.ivw(a, r, "fixed", "normal", .05);
        var g = PackageMrRegression.ivw(b, s, "fixed", "normal", .05);
        assertEquals(f.effect().estimate(), g.effect().estimate(), 1e-13);
        assertEquals(f.strength(), g.strength(), 1e-13);
        assertEquals(f.effect().standardError(), g.effect().standardError(), 1e-13);
        assertThrows(
                IllegalArgumentException.class,
                () ->
                        PackageMrRegression.ivw(
                                a,
                                new double[][] {{1, 1, 0}, {1, 1, 0}, {0, 0, 1}},
                                "fixed",
                                "normal",
                                .05));
    }

    @Test
    void zeroEffectsAndExactFitsRemainVisible() {
        var a = List.of(v("a", 1, .3, 0, 1), v("b", 2, .4, 0, 2));
        var r = PackageMrRegression.ivw(a, null, "random", "normal", .05);
        assertEquals(0, r.rse());
        assertTrue(Double.isNaN(r.effect().standardError()));
        assertThrows(
                IllegalArgumentException.class,
                () ->
                        PackageMrRegression.ivw(
                                List.of(v("a", 0, 1, 1, 1)), null, "fixed", "normal", .05));
    }

    @Test
    void eggerReorientsBothAssociationsAndReportsPackageDilution() {
        var d =
                List.of(
                        v("1", 1, .1, 3, 1),
                        v("2", -2, .15, -4.1, 1),
                        v("3", 3, .2, 5, 2),
                        v("4", -4, .2, -5.9, 2));
        var fit = PackageMrRegression.egger(d, null, .05);
        assertTrue(fit.effect().estimate() > .8 && fit.effect().estimate() < 1.1);
        assertTrue(fit.intercept().estimate() > 1.8 && fit.intercept().estimate() < 2.3);
        double[][] identity = {{1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}};
        var g = PackageMrRegression.egger(d, identity, .05);
        assertEquals(fit.effect().estimate(), g.effect().estimate(), 1e-13);
        assertTrue(Double.isNaN(g.iSquared()));
        assertNotEquals(MendelianRandomization.egger(d, .95).iSquaredGx(), fit.iSquared(), 1e-5);
    }

    @Test
    void namedAxesAreReorderedAndFailedOutputsAreActionable() throws Exception {
        var input = root.resolve("input.tsv");
        var ld = root.resolve("ld.tsv");
        Files.writeString(
                input,
                "variant_id\tbeta_exposure\tse_exposure\tbeta_outcome\tse_outcome\n"
                        + "a\t.2\t.1\t.3\t.1\n"
                        + "b\t-.3\t.2\t.05\t.1\n");
        Files.writeString(ld, "variant_id\tb\ta\na\t-.6\t1\nb\t1\t-.6\n");
        var d = MendelianRandomizationData.read(input, ld);
        assertEquals(-.6, d.ld()[0][1]);
        assertEquals(1, d.ld()[0][0]);
        assertEquals(
                0,
                invoke(
                        "ivw",
                        "--input",
                        input.toString(),
                        "--ld",
                        ld.toString(),
                        "--out",
                        root.resolve("good").toString()));
        assertTrue(Files.readString(root.resolve("good/WARNINGS.md")).contains("below 10"));
        Files.writeString(ld, "variant_id\tb\ta\na\t.2\t1\nb\t1\t.3\n");
        assertEquals(
                2,
                invoke(
                        "ivw",
                        "--input",
                        input.toString(),
                        "--ld",
                        ld.toString(),
                        "--out",
                        root.resolve("bad").toString()));
        assertTrue(Files.readString(root.resolve("bad/WARNINGS.md")).contains("Asymmetric"));
        assertFalse(Files.exists(root.resolve("bad/ivw.tsv")));
        assertEquals(
                3,
                invoke(
                        "ivw",
                        "--input",
                        root.resolve("absent").toString(),
                        "--out",
                        root.resolve("skip").toString()));
    }
}
