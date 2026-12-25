/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;
import java.util.stream.IntStream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SeuratTransferProjectionTest {
    @TempDir Path root;
    private static final int GENES = 15;
    private static final List<String> TRANSFER = List.of("predictions", "anchors", "neighbors", "scores", "weights");
    private static final List<String> PROJECTION = List.of("reference-pcs", "query-pcs", "loadings");
    // Shared genes are deliberately not in either matrix's natural order.
    private static final List<String> PANEL = IntStream.range(0, GENES)
            .mapToObj(i -> "g" + (i * 7 % GENES)).toList();

    private final double[][] ref = data(72, 20261225L);
    private final double[][] query = data(58, 20261226L);
    private Path r, q, features, labels;
    private int run;

    private static double[][] data(int cells, long seed) {
        var rng = new Random(seed);
        double[][] matrix = new double[cells][GENES];
        for (int i = 0; i < cells; i++) {
            for (int j = 0; j < GENES; j++) {
                matrix[i][j] = (i + 2 * j) % 9 == 0 ? 0 : rng.nextGaussian() * (1 + j / 8.0);
            }
        }
        return matrix;
    }

    private Path dense(String prefix, double[][] data, boolean reverse, boolean log) throws IOException {
        var text = new StringBuilder("cell\t").append(prefix).append("_extra");
        for (int j = 0; j < GENES; j++) text.append("\tg").append(reverse ? GENES - 1 - j : j);
        for (int i = 0; i < data.length; i++) {
            text.append('\n').append(prefix).append(i).append('\t').append(100 * i);
            for (int j = 0; j < GENES; j++) {
                double value = data[i][reverse ? GENES - 1 - j : j];
                text.append('\t').append(log ? Math.log1p(Math.exp(value)) : value);
            }
        }
        return Files.writeString(root.resolve(prefix + ".tsv"), text.append('\n'));
    }

    // The sparse representation omits the unselected feature, reverses the panel and skips zeros.
    private Path sparse(String prefix, double[][] data) throws IOException {
        Path dir = Files.createDirectory(root.resolve(prefix));
        var values = new StringBuilder();
        var cells = new StringBuilder();
        var genes = new StringBuilder();
        int nnz = 0;
        for (int j = GENES - 1; j >= 0; j--) genes.append("g").append(j).append('\n');
        for (int i = 0; i < data.length; i++) {
            cells.append(prefix).append(i).append('\n');
            for (int j = GENES - 1; j >= 0; j--) {
                if (data[i][j] == 0) continue;
                values.append(GENES - j).append(' ').append(i + 1).append(' ').append(data[i][j]).append('\n');
                nnz++;
            }
        }
        Files.writeString(dir.resolve("residuals.mtx"), "%%MatrixMarket matrix coordinate real general\n"
                + GENES + " " + data.length + " " + nnz + "\n" + values);
        Files.writeString(dir.resolve("barcodes.tsv"), cells);
        Files.writeString(dir.resolve("residual-features.tsv"), genes);
        return dir;
    }

    @BeforeEach void inputs() throws IOException {
        features = Files.writeString(root.resolve("panel.tsv"), "feature\n" + String.join("\n", PANEL) + "\n");
        var classes = new StringBuilder("cell\tlabel\n");
        for (int i = 0; i < ref.length; i++) classes.append("r").append(i).append("\tclass").append(i % 4).append('\n');
        labels = Files.writeString(root.resolve("labels.tsv"), classes);
        r = dense("r", ref, false, false);
        q = dense("q", query, false, false);
    }

    private Path invoke(int expected, Path reference, Path queries, String... extra) throws IOException {
        Path dir = root.resolve("out " + (++run));
        var args = new ArrayList<>(List.of("seurat-groups", "transfer", "--reference", reference.toString(),
                "--query", queries.toString(), "--labels", labels.toString(), "--k-anchor", "4",
                "--k-score", "12", "--k-weight", "12", "--out", dir.toString(), "--no-config", "--no-log"));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, JLinAlgCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        String status = Files.readString(dir.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":" + expected), status);
        if (expected != 0) {
            String code = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(code), log::toString);
            assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains(code));
            for (var names : List.of(PROJECTION, TRANSFER))
                for (String name : names) assertFalse(Files.exists(dir.resolve(name + ".tsv")), name);
        }
        return dir;
    }

    private Path project(int expected, String mode, int dims) throws IOException {
        return invoke(expected, r, q, "--projection", mode, "--features", features.toString(),
                "--dims", Integer.toString(dims));
    }

    private static void same(Path a, Path b, List<String> tables) throws IOException {
        for (String table : tables) {
            String file = table + ".tsv";
            assertEquals(-1L, Files.mismatch(a.resolve(file), b.resolve(file)), file);
        }
    }

    private static void checkCoordinates(Path dir, String table, String prefix, int count) throws IOException {
        var rows = Files.readAllLines(dir.resolve(table + ".tsv"));
        assertEquals(count + 1, rows.size());
        assertEquals("cell", rows.get(0).split("\t")[0]);
        assertEquals(4, rows.get(0).split("\t").length);
        for (int i = 0; i < count; i++) {
            String[] row = rows.get(i + 1).split("\t", -1);
            assertEquals(prefix + i, row[0]);
            assertEquals(4, row.length);
            for (int j = 1; j <= 3; j++) assertTrue(Double.isFinite(Double.parseDouble(row[j])));
        }
    }

    @Test void panelOrderDeterminesLoadingsAndIgnoresUnsharedExtras() throws IOException {
        Path fit = project(0, "sct", 3);
        var loadings = Files.readAllLines(fit.resolve("loadings.tsv"));
        assertEquals("feature", loadings.get(0).split("\t")[0]);
        assertEquals(PANEL, loadings.stream().skip(1).map(row -> row.split("\t")[0]).toList());
        checkCoordinates(fit, "reference-pcs", "r", ref.length);
        checkCoordinates(fit, "query-pcs", "q", query.length);
        q = dense("q", query, true, false);
        Path reordered = project(0, "sct", 3);
        same(fit, reordered, PROJECTION);
        same(fit, reordered, TRANSFER);
    }

    @Test void signedMatrixMarketExportsMatchDenseAndMixedInputs() throws IOException {
        Path dense = project(0, "sct", 3);
        r = sparse("r", ref);
        Path mixed = project(0, "sct", 3);
        q = sparse("q", query);
        Path sparse = project(0, "sct", 3);
        for (Path out : List.of(mixed, sparse)) {
            same(dense, out, PROJECTION);
            same(dense, out, TRANSFER);
        }
    }

    @Test void queryPerturbationDoesNotRefitTheReference() throws IOException {
        for (String mode : List.of("sct", "log")) {
            boolean log = mode.equals("log");
            r = dense("r", ref, false, log);
            q = dense("q", query, true, log);
            Path first = project(0, mode, 3);
            double[][] changed = data(query.length, 117L);
            q = dense("q", changed, true, log);
            Path second = project(0, mode, 3);
            same(first, second, List.of("reference-pcs", "loadings"));
            assertNotEquals(-1L, Files.mismatch(first.resolve("query-pcs.tsv"), second.resolve("query-pcs.tsv")));
        }
    }

    @Test void exportedCoordinatesReplayTheCompleteTransfer() throws IOException {
        for (String mode : List.of("sct", "log")) {
            boolean log = mode.equals("log");
            r = dense("r", ref, true, log);
            q = dense("q", query, false, log);
            Path fit = project(0, mode, 3);
            Path replay = invoke(0, fit.resolve("reference-pcs.tsv"), fit.resolve("query-pcs.tsv"));
            same(fit, replay, TRANSFER);
            assertEquals(query.length + 1, Files.readAllLines(replay.resolve("predictions.tsv")).size());
        }
    }

    @Test void missingOrRepeatedPanelGenesCannotBeSilentlyDropped() throws IOException {
        String original = Files.readString(features);
        for (String extra : List.of("r_extra", "q_extra", "absent", "g0")) {
            Files.writeString(features, original + extra + "\n");
            project(2, "sct", 3);
        }
    }

    @Test void savedSubsetPreservesOriginalComponentNamesAndPredictions() throws IOException {
        var first = invoke(0, r, q, "--projection","sct","--features",features.toString(),"--components","2,3,5");
        var second = invoke(0, r, q, "--projection","sct","--features",features.toString(),"--dims","3",
                "--pca","saved","--reference-pcs",first.resolve("reference-pcs.tsv").toString(),
                "--loadings",first.resolve("loadings.tsv").toString());
        for (String name : PROJECTION)
            assertEquals(-1L, Files.mismatch(first.resolve(name+".tsv"),second.resolve(name+".tsv")));
        for (String name : TRANSFER)
            assertEquals(-1L, Files.mismatch(first.resolve(name+".tsv"),second.resolve(name+".tsv")));
    }

    @Test void aSubsetMustNotSplitTiedComponents() {
        double[][] a = {{2,0,0,0},{0,2,0,0},{0,0,1,0},{0,0,0,.5},{0,0,0,0}};
        var ex = assertThrows(IllegalArgumentException.class, () ->
                org.jlinalg.singlecell.SeuratTransferProjection.project(a, a,
                        org.jlinalg.singlecell.SeuratTransferProjection.Layer.SCT,
                        org.jlinalg.singlecell.SeuratTransferProjection.Basis.GRAM, new int[]{2,3}, null, null));
        assertTrue(ex.getMessage().contains("tied"));
    }

    @Test void explicitExpressionModeNeedsAFeatureList() throws IOException {
        invoke(2, r, q, "--projection", "sct", "--dims", "3");
        invoke(2, r, q, "--projection", "log", "--dims", "3");
    }

    @Test void invalidProjectionAndDimensionSettingsFail() throws IOException {
        project(2, "unknown", 3);
        project(2, "sct", 0);
        project(2, "sct", GENES + 1);
        project(2, "log", 3); // Negative residuals are not log-normalized expression.
    }

    @Test void constantReferencePanelCannotProduceAPcaBasis() throws IOException {
        for (double[] row : ref) Arrays.fill(row, 1);
        r = dense("r", ref, false, false);
        project(2, "sct", 3);
    }

    @Test void missingFilesSkipBeforeAnyProductsArePublished() throws IOException {
        Path original = features;
        features = root.resolve("missing.tsv");
        project(3, "sct", 3);
        features = original;
        q = sparse("q", query);
        Files.delete(q.resolve("barcodes.tsv"));
        project(3, "sct", 3);
        q = root.resolve("absent-query.tsv");
        project(3, "sct", 3);
    }
}
