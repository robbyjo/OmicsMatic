/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.List;
import java.util.function.IntBinaryOperator;
import java.util.zip.GZIPOutputStream;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class PretextMapCliTest {
    @TempDir Path root;

    private static String matrix(int n, IntBinaryOperator upper) {
        var text = new StringBuilder("bin");
        for (int i = 0; i < n; i++) text.append("\tb").append(i);
        for (int i = 0; i < n; i++) {
            text.append("\nb").append(i);
            for (int j = 0; j < n; j++) {
                int count = i == j ? 1600 : upper.applyAsInt(Math.min(i, j), Math.max(i, j));
                text.append('\t').append(count);
            }
        }
        return text.append('\n').toString();
    }

    private static String sample() {
        return matrix(32, (i, j) -> (i + j) % 7 == 0 ? 0 : 1 + (i * 43 + j * 17) % 200);
    }

    private Path counts(String text) throws IOException {
        return Files.writeString(root.resolve("counts.tsv"), text);
    }

    private Path run(Path input, int expected) throws IOException {
        Path out = root.resolve("contrast result");
        String[] args = {"contrast", "--input", input.toString(), "--out", out.toString()};
        byte[] before = Files.exists(input) ? Files.readAllBytes(input) : null;
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, PretextMapCli.run(args, stream, stream),
                    () -> log.toString(StandardCharsets.UTF_8));
        }
        if (before != null) assertArrayEquals(before, Files.readAllBytes(input));
        String status = Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+", "");
        assertTrue(status.contains("\"exit_code\":" + expected), status);
        assertTrue(Files.isRegularFile(out.resolve("manifest.yaml")));
        if (expected != 0) {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(StandardCharsets.UTF_8).contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            assertFalse(Files.exists(out.resolve("levels.tsv")));
        }
        return out;
    }

    @Test void helpIsRoutedThroughMain() {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(0, JLinAlgCli.run(new String[]{"pretext-map", "--help"}, stream, stream));
        }
        String help = log.toString(StandardCharsets.UTF_8);
        for (String word : List.of("contrast", "--input", "--out")) assertTrue(help.contains(word), help);
    }

    @Test void gzipToSymmetricDisplayLevelsAndViewer() throws Exception {
        Path input = root.resolve("counts.tsv.gz");
        String text = sample();
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(input))) {
            gzip.write(text.getBytes(StandardCharsets.UTF_8));
        }
        Path levels = run(input, 0).resolve("levels.tsv");
        List<String> rows = Files.readAllLines(levels);
        assertEquals(33, rows.size());
        assertEquals(text.substring(0, text.indexOf('\n')), rows.get(0));
        int[][] grid = new int[32][32];
        var distinct = new HashSet<Integer>();
        for (int i = 0; i < 32; i++) {
            String[] fields = rows.get(i + 1).split("\t", -1);
            assertEquals(33, fields.length);
            assertEquals("b" + i, fields[0]);
            for (int j = 0; j < 32; j++) {
                int level = Integer.parseInt(fields[j + 1]);
                assertTrue(level >= 0 && level <= 255);
                if (j < i) assertEquals(grid[j][i], level);
                grid[i][j] = level;
                distinct.add(level);
            }
        }
        // PretextMap 0.1.9 reference image from docs/literature/pretext-map/verify.py.
        assertEquals(40, distinct.size());
        assertArrayEquals(new int[]{0, 93, 82, 135, 229, 240, 140, 0, 251, 164, 251, 192},
                java.util.Arrays.copyOf(grid[0], 12));
        var digest = java.security.MessageDigest.getInstance("SHA-256");
        assertEquals("45d2d47ea3450dd0c933a1459d784e098ea95bdea2fa14fe2bb839eafbd1b211",
                java.util.HexFormat.of().formatHex(digest.digest(Files.readAllBytes(levels))));
        assertTrue(Files.readString(levels.resolveSibling("WARNINGS.md")).contains("32 diagonal levels"));
        Path view = root.resolve("rendered");
        String[] args = {"render", "--input", levels.toString(), "--out", view.toString()};
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(0, PretextViewCli.run(args, stream, stream), () -> log.toString(StandardCharsets.UTF_8));
        }
        var image = ImageIO.read(view.resolve("matrix.png").toFile());
        assertEquals(32, image.getHeight());
        assertEquals(32, image.getWidth());
        assertEquals("10\tb10", Files.readAllLines(view.resolve("axes.tsv")).get(11));
    }

    private void noResult(String text) throws IOException {
        Path out = run(counts(text), 0);
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("NO_RESULT"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_RESULT"));
        assertFalse(Files.exists(out.resolve("levels.tsv")));
    }

    @ParameterizedTest
    @ValueSource(ints = {0, 40})
    void emptyOrFlatOffDiagonalHasNoContrast(int count) throws IOException {
        noResult(matrix(32, (i, j) -> count));
    }

    @Test void unsignedBoundaryAndPaddedZeroAreValidCounts() throws IOException {
        noResult("bin\tA\tB\nA\t65535\t00000\nB\t0\t65535\n");
    }

    private static String sparse(int pairs) {
        return matrix(10, (i, j) -> j * (j - 1) / 2 + i < pairs ? 1 + i + j : 0);
    }

    @Test void fortyTwoUniquePairsGiveZeroHistogramCutoff() throws IOException {
        noResult(sparse(42));
    }

    @Test void fortyThreeUniquePairsGivePositiveHistogramCutoff() throws IOException {
        assertEquals(11, Files.readAllLines(run(counts(sparse(43)), 0).resolve("levels.tsv")).size());
    }

    @Test void unsignedConversionBelowZeroIsNotAColor() throws IOException {
        noResult(matrix(16, (i, j) -> (i + j) % 2 == 0 ? 400 : 800).replace("1600", "1"));
        assertTrue(Files.readString(root.resolve("contrast result/WARNINGS.md")).contains("diagonal"));
    }

    @Test void missingInputSkips() throws IOException {
        run(root.resolve("absent.tsv"), 3);
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "bin\n", "bins\tx\nx\t1", "bin\tNA\nNA\t2", "bin\tbin\nbin\t1",
            "bin\t.x\n.x\t0", "bin\tabcdefghijklmnopqrstuvwxyz\nabcdefghijklmnopqrstuvwxyz\t1",
            "bin\tx\tx\nx\t0\t0\nx\t0\t0", "bin\tx\ny\t1", "bin\tx\nx\t1\nx\t1", "bin\tx\n",
            "bin\tx\nx\t", "bin\tx\nx\t1\t2", "bin\tx\nx\t-1", "bin\tx\nx\t65536", "bin\tx\nx\t000001",
            "bin\tx\nx\t0.2", "bin\tx\nx\tNaN", "bin\tx\ty\nx\t1\t2\ny\t1\t2"})
    void invalidMatrixLeavesNoDisplay(String text) throws IOException {
        run(counts(text), 2);
    }

    @Test void existingDirectoryIsPreserved() throws IOException {
        Path out = Files.createDirectory(root.resolve("prior"));
        Path prior = Files.writeString(out.resolve("levels.tsv"), "preserve");
        String[] args = {"contrast", "--input", counts(sample()).toString(), "--out", out.toString()};
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(2, PretextMapCli.run(args, stream, stream));
        }
        assertEquals("preserve", Files.readString(prior));
        assertFalse(Files.exists(out.resolve("analysis-status.json")));
    }
}
