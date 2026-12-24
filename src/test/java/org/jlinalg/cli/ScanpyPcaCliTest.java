/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ScanpyPcaCliTest {
    @TempDir Path tmp;
    private static final String CELLS = "cell\na\nb\nc\nd\ne\n";
    // In cell order A, B and C center to orthogonal vectors with squared norms 20, 12 and 6.
    // The much larger D would dominate the fit if the mask were applied only after PCA.
    private static final String MATRIX = "gene\te\tc\ta\tb\td\nA\t5\t5\t0\t5\t5\n"
            + "D\t0\t0\t500\t0\t0\nB\t0\t0\t1\t4\t0\nC\t0\t3\t1\t1\t0\n";
    private static final String MTX = "%%MatrixMarket matrix coordinate real general\n4 5 10\n"
            + "4 3 3\n1 4 5\n3 1 1\n2 1 500\n1 2 5\n4 2 1\n3 2 4\n1 3 5\n1 5 5\n4 1 1\n";
    private static final String MASK = "gene\nB\nC\nA\n";

    @Test void centeredComponentsRespectGeneMaskAndCellNames() throws IOException {
        String flags = write("flags.tsv", "gene\thighly_variable\nC\tTrue\nB\tTrue\nD\tFalse\nA\tTrue\n");
        Path out = run(0, "dense", MATRIX, "--mask", flags, "--mask-column", "highly_variable",
                "--solver", "dense", "--dtype", "float64", "--orientation", "feature");
        checkFit(out);
        var mask = read(out, "gene-mask", "gene", "selected");
        assertEquals(List.of("A","D","B","C"), mask.stream().map(r -> r.get("gene")).toList());
        assertEquals(List.of("true","false","true","true"), mask.stream().map(r -> r.get("selected")).toList());
        var variance = read(out, "variance", "component", "variance", "variance_ratio", "cumulative_ratio");
        assertEquals(2, variance.size());
        assertEquals(5, value(variance.get(0), "variance"), 1e-9);
        assertEquals(3, value(variance.get(1), "variance"), 1e-9);
        // The denominator includes C even though the third PC was not requested.
        assertEquals(20.0/38, value(variance.get(0), "variance_ratio"), 1e-9);
        assertEquals(12.0/38, value(variance.get(1), "variance_ratio"), 1e-9);
        assertEquals(32.0/38, value(variance.get(1), "cumulative_ratio"), 1e-9);
    }

    @Test void sparseImplicitZerosAndUnorderedSubsetMatchCenteredFit() throws IOException {
        String genes = write("genes.tsv", "gene\nA\nD\nB\nC\n");
        Path out = run(0, "sparse", MTX, "--genes", genes, "--mask", write("subset.tsv", MASK),
                "--solver", "sparse", "--components", "2", "--dtype", "float64");
        checkFit(out);
    }

    private static void checkFit(Path out) throws IOException {
        var scores = read(out, "scores", "cell", "PC1", "PC2");
        assertEquals(5, scores.size());
        double[][] expected = {{-4,0},{1,3},{1,-1},{1,-1},{1,-1}};
        for (int i = 0; i < expected.length; i++) {
            var row = scores.get(i);
            assertEquals("abcde".substring(i,i+1), row.get("cell"));
            for (int j = 0; j < 2; j++)
                assertEquals(expected[i][j], value(row, "PC" + (j+1)), 1e-8);
        }
        var loadings = read(out, "loadings", "gene", "PC1", "PC2");
        assertEquals(List.of("A","D","B","C"), loadings.stream().map(r -> r.get("gene")).toList());
        for (var row : loadings) {
            assertEquals("A".equals(row.get("gene")) ? 1 : 0, value(row, "PC1"), 1e-8);
            assertEquals("B".equals(row.get("gene")) ? 1 : 0, value(row, "PC2"), 1e-8);
        }
    }

    @Test void sampleOrientationFlipsBothSidesAndRetainsOriginalPcLabels() throws IOException {
        Path out = run(0, "subset", MATRIX, "--mask", write("use.tsv", MASK),
                "--orientation", "sample", "--exclude-pcs", "1");
        var scores = read(out, "scores", "cell", "PC1", "PC2");
        var loadings = read(out, "loadings", "gene", "PC1", "PC2");
        assertEquals(4, value(scores.get(0), "PC1"), 1e-6);
        assertEquals(-1, value(loadings.get(0), "PC1"), 1e-6);
        var selected = read(out, "selected-scores", "cell", "PC2");
        assertEquals(5, selected.size());
        assertFalse(selected.get(0).containsKey("PC1"));
        assertEquals(3, value(selected.get(1), "PC2"), 1e-6);
        assertEquals(List.of("false","true"), read(out, "variance", "retained")
                .stream().map(r -> r.get("retained")).toList());
    }

    @Test void varianceTargetRetainsOnlyPrefixIncludingFirstCrossing() throws IOException {
        Path out = run(0, "threshold", MATRIX, "--mask", write("targets.tsv", MASK), "--variance-target", "0.50");
        var selected = read(out, "selected-scores", "cell", "PC1");
        assertFalse(selected.get(0).containsKey("PC2"));
        assertEquals(List.of("true","false"), read(out, "variance", "retained")
                .stream().map(r -> r.get("retained")).toList());
    }

    @Test void missingInputSkipsAndInvalidValuesFailWithoutPartialTables() throws IOException {
        run(3, "missing", null);
        run(2, "badvalue", MATRIX.replace("500", "NaN"));
        run(2, "badcell", MATRIX.replace("\ta\t", "\tunknown\t"));
        run(2, "badoption", MATRIX, "--components", "0");
        run(2, "duplicate", MATRIX, "--mask", write("repeat.tsv", MASK + "A\n"));
        run(2, "malformed", MTX.replace("1 2 5", "1 4 5"),
                "--genes", write("genes.tsv", "gene\nA\nD\nB\nC\n"));
    }

    @Test void strictMasksAndUnreachableTargetsFailClosed() throws IOException {
        run(2, "flat", "gene\ta\tb\tc\td\te\nA\t0\t0\t0\t0\t0\nB\t5\t5\t5\t5\t5\n");
        run(2, "missingFlags", MATRIX, "--mask", write("partial.tsv", "gene\thvg\nA\ttrue\nB\ttrue\n"),
                "--mask-column", "hvg");
        run(2, "withoutFlagColumn", MATRIX, "--mask", write("all.tsv",
                "gene\thvg\nA\ttrue\nB\ttrue\nC\ttrue\nD\tfalse\n"));
        run(2, "unknownGene", MATRIX, "--mask", write("extra.tsv", MASK + "other\n"));
        run(2, "allExcluded", MATRIX, "--components", "1", "--exclude-pcs", "1");
        run(2, "unreachable", MATRIX, "--mask", write("chosen.tsv", MASK), "--variance-target", ".95");
    }

    @Test void trailingSparseAxesAgreeWithDenseDespiteADominantFirstComponent() throws Exception {
        var random = new java.util.Random(52);
        int n = 210, p = 184, k = 10;
        double[][] x = new double[n][p];
        var matrix = new StringBuilder("gene");
        var cells = new StringBuilder("cell\n");
        for (int i=0;i<n;i++) {
            matrix.append("\tc").append(i);
            cells.append('c').append(i).append('\n');
        }
        for (int j=0;j<p;j++) {
            matrix.append("\ng").append(j);
            for (int i=0;i<n;i++) {
                if (random.nextDouble()<.20) x[i][j] = random.nextGaussian()*(j==0 ? 45 : 1);
                matrix.append('\t').append(x[i][j]);
            }
        }
        var input = ScanpyPcaInput.read(Path.of(write("x.tsv",matrix.toString())),null,
                Path.of(write("cells.tsv",cells.toString())),null,null);
        var sparse = ScaterPca.fit(input.assay(),k,"sparse",1e-12);
        var dense = org.jlinalg.stats.SklearnPca.fit(x,k,null,org.jlinalg.stats.SklearnPca.Orientation.FEATURE);
        assertTrue(sparse.maxRelativeResidual() <= 1e-12);
        for (int j=0;j<p;j++) assertArrayEquals(dense.loadings()[j],sparse.rotation()[j],2e-8);
    }

    private static double value(Map<String,String> row, String key) {
        return Double.parseDouble(row.get(key));
    }

    private static List<Map<String,String>> read(Path out, String name, String... columns) throws IOException {
        try (var parser = AnalysisFileSupport.open(out.resolve("results/" + name + ".tsv"), columns)) {
            return parser.getRecords().stream().map(row -> row.toMap()).toList();
        }
    }

    private String write(String name, String text) throws IOException {
        return Files.writeString(tmp.resolve(name), text).toString();
    }

    private Path run(int code, String name, String contents, String... options) throws IOException {
        Path matrix = tmp.resolve(name + (contents != null && contents.startsWith("%%") ? ".mtx" : ".tsv"));
        if (contents != null) Files.writeString(matrix, contents);
        Path out = tmp.resolve(name);
        var args = new ArrayList<>(List.of("pca", "--matrix", matrix.toString(),
                "--cells", write(name + "-cells.tsv", CELLS), "--out", out.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int actual = ScanpyWorkflowCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(code, actual, log.toString(StandardCharsets.UTF_8));
        }
        if (code != 0) {
            assertTrue(Files.isRegularFile(out.resolve("analysis-status.json")));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code == 3 ? "SKIP3" : "FAIL2"));
            for (String file : List.of("scores", "loadings", "gene-mask", "selected-scores", "variance"))
                assertFalse(Files.exists(out.resolve("results/" + file + ".tsv")));
        }
        return out;
    }
}
