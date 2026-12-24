/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class Deseq2ContrastCliTest {
    @TempDir Path dir;
    private int attempt;
    private static final String COUNTS = "gene a1 a2 a3 b1 b2 b3 c1 c2 c3\n"
            + "up 4 5 6 38 40 42 9 10 11\nempty 0 0 0 0 0 0 0 0 0\ndown 4 5 6 9 10 11 38 40 42\n";
    private static final String DESIGN = "sample Intercept B C\n"
            + "a1 1 0 0\na2 1 0 0\na3 1 0 0\nb1 1 1 0\nb2 1 1 0\nb3 1 1 0\nc1 1 0 1\nc2 1 0 1\nc3 1 0 1\n";
    private static final String NULL_MODEL = "sample Intercept\na1 1\na2 1\na3 1\nb1 1\nb2 1\nb3 1\nc1 1\nc2 1\nc3 1\n";
    private static final String HEADER = "coefficient weight\n";
    private static final String DIFFERENCE = HEADER + "Intercept 0\nB 1\nC -1\n";
    private static final String REVERSE = HEADER + "Intercept 0\nB -1\nC 1\n";

    private Path table(String name, String content) throws IOException {
        Path path = dir.resolve(name + " " + attempt + ".tsv");
        if (content != null) Files.writeString(path, content.replace(' ', '\t'));
        return path;
    }

    private Path run(int exit, String weights, String... options) throws IOException {
        Path out = dir.resolve("fit " + (++attempt));
        var args = new ArrayList<>(List.of("deseq2-tools", "fit", "--no-config", "--no-log",
                "--out", out.toString(), "--filtering", "false", "--counts", table("counts", COUNTS).toString(),
                "--design", table("design", DESIGN).toString(),
                "--dispersions", table("disp", "gene dispersion\nup 0.12\nempty NA\ndown 0.12\n").toString(),
                "--size-factors", table("unit", NULL_MODEL.replace("Intercept", "sizeFactor")).toString(),
                "--contrast", table("weights", weights).toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(exit, JLinAlgCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        if (exit != 0) {
            String code = exit == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(code), log::toString);
            for (String file : List.of("results.tsv", "selected.tsv", "mu.tsv", "audit.tsv"))
                assertFalse(Files.exists(out.resolve(file)), file);
            if (exit == 3) assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code));
        }
        return out;
    }

    private List<String[]> results(String weights, String... options) throws IOException {
        var lines = Files.readAllLines(run(0, weights, options).resolve("results.tsv"));
        assertEquals(4, lines.size());
        assertEquals("gene\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj", lines.get(0));
        return lines.stream().skip(1).map(line -> line.split("\t", -1)).toList();
    }

    private static double value(String[] row, int column) {
        double x = Double.parseDouble(row[column]);
        assertTrue(Double.isFinite(x), row[0]);
        return x;
    }

    @Test void sharedReferenceCancelsAndSignReversalPreservesTwoSidedInference() throws IOException {
        var forward = results(DIFFERENCE);
        var reverse = results(REVERSE);
        assertEquals(List.of("up", "empty", "down"), forward.stream().map(row -> row[0]).toList());
        assertEquals(0, value(forward.get(1), 1));
        for (int j = 2; j <= 6; j++) assertEquals("NA", forward.get(1)[j]);

        // For three replicates at mean m, var(log(mean)) is (1/m + dispersion)/3.
        // B-A and C-A share A, so var(B-C) has no contribution from the noisy A group.
        double expected = Math.sqrt((1.0 / 40 + 1.0 / 10 + 2 * .12) / 3) / Math.log(2);
        for (int i : List.of(0, 2)) {
            var f = forward.get(i);
            var r = reverse.get(i);
            assertEquals(i == 0 ? 2 : -2, value(f, 2), 1e-4);
            assertEquals(expected, value(f, 3), 1e-5); // allow the small fitting ridge
            assertEquals(value(f, 2) / value(f, 3), value(f, 4), 1e-9);
            assertTrue(value(f, 5) > 0 && value(f, 5) <= value(f, 6) && value(f, 6) < .001);
            for (int j : List.of(2, 4)) assertEquals(-value(f, j), value(r, j), 1e-10);
            for (int j : List.of(3, 5, 6)) assertEquals(value(f, j), value(r, j), 1e-10);
        }
    }

    @Test void directionalTestsApplyThresholdToContrastAndKeepTheOppositeTail() throws IOException {
        var two = results(DIFFERENCE).get(0);
        var one = results(DIFFERENCE, "--alternative", "greater").get(0);
        assertEquals(value(two, 5) / 2, value(one, 5), 1e-12);
        var greater = results(DIFFERENCE, "--alternative", "greater", "--lfc-threshold", "1");
        var less = results(REVERSE, "--alternative", "less", "--lfc-threshold", "1");
        var up = greater.get(0);
        assertEquals((value(up, 2) - 1) / value(up, 3), value(up, 4), 1e-9);
        assertTrue(value(up, 5) > .02 && value(up, 5) < .03);
        assertEquals(0, value(greater.get(2), 4));
        assertTrue(value(greater.get(2), 5) > .99);
        for (int i : List.of(0, 2)) {
            assertEquals(-value(greater.get(i), 4), value(less.get(i), 4), 1e-10);
            assertEquals(value(greater.get(i), 5), value(less.get(i), 5), 1e-10);
        }
    }

    @Test void fractionalWeightsIncludeTheSharedReferenceVariance() throws IOException {
        var row = results(HEADER + "Intercept 0\nB 0.5\nC 0.5\n").get(0);
        // log2(sqrt(40 * 10) / 5). The reference has weight -1 in group-mean coordinates.
        double variance = (1.0 / 5 + .12 + .25 * (1.0 / 40 + 1.0 / 10 + 2 * .12)) / 3;
        assertEquals(2, value(row, 2), 1e-4);
        assertEquals(Math.sqrt(variance) / Math.log(2), value(row, 3), 1e-5);
    }

    @ParameterizedTest
    @ValueSource(strings = {"Intercept 0\nB 1\n", "Intercept 0\nB 1\nB -1\n", "Intercept 0\nC -1\nB 1\n",
            "Intercept 0\nB 1\nunknown -1\n", "Intercept 0\nB 1\nC -1\nextra 0\n", "Intercept 0\nB 0\nC 0\n",
            "Intercept 0\nB NaN\nC -1\n", "Intercept 0\nB Infinity\nC -1\n", "Intercept 0\nB NA\nC -1\n"})
    void rejectInvalidWeightsBeforePublishingAnyResults(String rows) throws IOException {
        run(2, HEADER + rows);
    }

    @Test void rejectWrongSchemaAndConflictingRequests() throws IOException {
        run(2, DIFFERENCE.replace("weight", "estimate"));
        run(2, DIFFERENCE, "--coefficient", "B");
        run(2, DIFFERENCE, "--test", "lrt", "--reduced", table("reduced", NULL_MODEL).toString());
    }

    @Test void missingContrastSkipsTheFamilyWithAnActionableWarning() throws IOException {
        run(3, null);
    }
}
