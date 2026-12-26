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

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class SeuratPcaCliTest {
    @TempDir Path dir;
    private int trial;
    // Orthogonal columns after centering, with distinct norms. Only x has a nonzero mean.
    private static final String MATRIX = "cell x y z flat\n01 6 2 1 7\n1 6 -2 -1 7\nb 0 2 -1 7\na 0 -2 1 7\n";
    private static final List<String> CELLS = List.of("01", "1", "b", "a");
    private static final double EPS = 1e-11;

    private Path input(String text) throws IOException {
        return Files.writeString(Files.createTempFile(dir, "input data ", ".tsv"), text.replace(' ', '\t'));
    }

    private Path run(int expected, String... options) throws IOException {
        Path out = dir.resolve("result " + (++trial));
        var args = new ArrayList<>(List.of(options));
        args.addAll(List.of("--out", out.toString()));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, JLinAlgCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        String status = Files.readString(out.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":" + expected), status);
        if (expected != 0) {
            String code = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(code), log::toString);
            String warnings = Files.readString(out.resolve("WARNINGS.md"));
            assertTrue(warnings.contains(code), warnings);
            if (expected == 3) assertTrue(warnings.contains("Restore"), warnings);
            assertFalse(Files.exists(out.resolve("work")));
        }
        return out;
    }

    private Path pca(int expected, Path scaled, String... options) throws IOException {
        var args = new ArrayList<>(List.of("seurat-groups", "pca", "--scaled", scaled.toString()));
        args.addAll(List.of(options));
        Path out = run(expected, args.toArray(String[]::new));
        for (String file : List.of("scores.tsv", "loadings.tsv", "features.tsv", "centers.tsv", "variance.tsv"))
            assertEquals(expected == 0, Files.isRegularFile(out.resolve(file)), file);
        return out;
    }

    private static double[][] read(Path path, String header, List<String> ids) throws IOException {
        List<String> lines = Files.readAllLines(path);
        assertEquals(header, lines.get(0));
        assertEquals(ids.size() + 1, lines.size());
        double[][] x = new double[ids.size()][header.split("\t").length - 1];
        for (int i = 0; i < x.length; i++) {
            String[] row = lines.get(i + 1).split("\t", -1);
            assertEquals(ids.get(i), row[0]);
            assertEquals(x[i].length + 1, row.length);
            for (int j = 0; j < x[i].length; j++) {
                x[i][j] = Double.parseDouble(row[j + 1]);
                assertTrue(Double.isFinite(x[i][j]), lines.get(i + 1));
            }
        }
        return x;
    }

    @Test void preservesRequestedAxesAndAuditsEveryRankedFeature() throws IOException {
        Path features = input("feature rank\nz 1\nabsent 2\ny 3\nz 4\nflat 5\nx 6\n");
        Path out = pca(0, input(MATRIX), "--components", "3,1", "--features", features.toString());
        assertEquals(List.of("request\tfeature\tstatus", "1\tz\tkept", "2\tabsent\tmissing",
                "3\ty\tkept", "4\tz\tduplicate", "5\tflat\tconstant", "6\tx\tkept"),
                Files.readAllLines(out.resolve("features.tsv")));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("completed-with-warnings"));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
        double[][] v = read(out.resolve("loadings.tsv"), "feature\tPC_3\tPC_1", List.of("z", "y", "x"));
        double[][] scores = read(out.resolve("scores.tsv"), "cell\tPC_3\tPC_1", CELLS);
        // Either singular-vector sign is valid. The same sign must appear in the scores.
        assertEquals(1, Math.abs(v[0][0]), EPS);
        assertEquals(1, Math.abs(v[2][1]), EPS);
        assertEquals(0, v[0][1], EPS);
        assertEquals(0, v[2][0], EPS);
        assertArrayEquals(new double[]{0, 0}, v[1], EPS);
        double[][] expected = {{1, 3}, {-1, 3}, {-1, -3}, {1, -3}};
        for (int i = 0; i < expected.length; i++) {
            assertEquals(expected[i][0], scores[i][0] * v[0][0], EPS);
            assertEquals(expected[i][1], scores[i][1] * v[2][1], EPS);
        }
    }

    @Test void exactRecentersAndUncenteredPreservesFeatureOffset() throws IOException {
        Path data = input(MATRIX);
        for (String method : List.of("exact", "uncentered")) {
            boolean center = method.equals("exact");
            Path features = input((center ? "gene" : "feature") + "\ny\nx\nz\n");
            Path out = pca(0, data, "--dims", "2", "--method", method, "--features", features.toString());
            double[][] v = read(out.resolve("loadings.tsv"), "feature\tPC_1\tPC_2", List.of("y", "x", "z"));
            double[][] scores = read(out.resolve("scores.tsv"), "cell\tPC_1\tPC_2", CELLS);
            for (int i = 0; i < CELLS.size(); i++) {
                double x = (i < 2 ? 6 : 0) - (center ? 3 : 0);
                assertEquals(x, scores[i][0] * v[1][0], EPS);
                assertEquals(i % 2 == 0 ? 2 : -2, scores[i][1] * v[0][1], EPS);
            }
        }
    }

    @Test void scaleAndPcaFeedJavaUmapWithoutChangingCellIdentifiers() throws IOException {
        Path expression = input("cell x y z\n01 6 2 4\n1 5 0 3\nb 3 2 1\na -1 -2 4\n"
                + "f 0 -1 7\nd 8 2 0\ng 3 4 -2\ne -3 5 4\n");
        var ids = List.of("01", "1", "b", "a", "f", "d", "g", "e");
        Path scale = run(0, "seurat-groups", "scale", "--expression", expression.toString(), "--normalize", "none");
        Path pcs = pca(0, scale.resolve("scaled.tsv"), "--components", "3,1");
        read(pcs.resolve("scores.tsv"), "cell\tPC_3\tPC_1", ids);
        Path map = run(0, "cell-embed", "--method", "umap", "--engine", "java",
                "--matrix", pcs.resolve("scores.tsv").toString(), "--metric", "cosine",
                "--neighbors", "4", "--epochs", "20", "--seed", "17", "--init", "random");
        read(map.resolve("results.tsv"), "obs_id\tUMAP1\tUMAP2", ids);
        assertTrue(Files.readAllLines(map.resolve("graph.tsv")).size() > 1);
    }

    @Test void rejectsConflictingOrInvalidComponentSelectionsAndUnsupportedMethod() throws IOException {
        Path data = input(MATRIX);
        pca(2, data);
        pca(2, data, "--dims", "2", "--components", "1,2");
        pca(2, data, "--dims", "0");
        pca(2, data, "--dims", "2", "--method", "unknown");
        for (String components : List.of("0", "2,2", "1,,2", "4", "2.5"))
            pca(2, data, "--components", components);
    }

    @Test void malformedMatricesAndEmptyEffectivePanelWithholdAllResults() throws IOException {
        for (String bad : List.of(MATRIX.replace("01 ", "1 "), MATRIX.replace("x y", "x x"),
                MATRIX.replace("b 0", "b NaN"), MATRIX.replace("1 6 -2", "1 6")))
            pca(2, input(bad), "--dims", "1");
        Path data = input(MATRIX);
        for (String panel : List.of("feature\nflat\nabsent\n", "feature rank\nx 2\ny 1\n",
                "feature rank\nx 1\ny 3\n", "feature other\nx 1\n"))
            pca(2, data, "--dims", "1", "--features", input(panel).toString());
    }

    @Test void rejectsRankDeficiencyAndSplittingTiedAxes() throws IOException {
        pca(2, input("cell x y\na 1 2\nb 2 4\nc 3 6\nd 4 8\n"), "--dims", "2");
        Path tied = input("cell x y\na 1 1\nb 1 -1\nc -1 1\nd -1 -1\n");
        pca(2, tied, "--dims", "1");
        pca(0, tied, "--dims", "2");
    }

    @Test void missingDataOrRequestedPanelSkipsWithoutPartialResults() throws IOException {
        Path missing = dir.resolve("missing.tsv");
        pca(3, missing, "--dims", "1");
        pca(3, input(MATRIX), "--dims", "1", "--features", missing.toString());
    }
}
