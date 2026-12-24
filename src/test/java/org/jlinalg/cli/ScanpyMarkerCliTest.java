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

class ScanpyMarkerCliTest {
    @TempDir Path tmp;
    private static final String CELLS = "cell\tgroup\na\tA\nb\tA\nc\tB\nd\tB\ne\tC\nf\tC\n";
    private static final String HEADER = "gene\ta\tb\tc\td\te\tf\n";
    private static final String DENSE = HEADER + "X\t2\t3\t0\t1\t4\t5\n"
            + "Y\t0\t0\t0\t0\t0\t0\nZ\t1\t1\t1\t1\t1\t1\n";
    private static final String MARKET = "%%MatrixMarket matrix coordinate real general\n";
    private static final String MARKERS = "results/markers.tsv";

    @Test void namedReferenceRanksOnlyTheSelectedPair() throws IOException {
        var rows = run(0, "pair", DENSE, CELLS, "--group", "A", "--reference", "B");
        assertEquals(3, rows.size());
        var x = rows.get(0);
        assertEquals("A", x.get("group"));
        assertEquals("X", x.get("names"));
        // The two active ranks are 3 and 4 among four cells. No continuity correction.
        assertEquals(2 / Math.sqrt(5.0 / 3), number(x, "scores"), 1e-6);
        assertEquals(0.1213352503584821, number(x, "pvals"), 1e-13);
        double ratio = (Math.expm1(2.5) + 1e-9) / (Math.expm1(.5) + 1e-9);
        assertEquals(Math.log(ratio) / Math.log(2), number(x, "logfoldchanges"), 1e-6);
        assertEquals(1, number(x, "pct_nz_group"));
        assertEquals(.5, number(x, "pct_nz_reference"));
    }

    @Test void restIncludesCellsFromEveryOtherGroupAndAllTiesScoreZero() throws IOException {
        var rows = run(0, "rest", DENSE, CELLS, "--group", "A", "--tie-correct", "true");
        assertEquals(3, rows.size());
        for (var row : rows) {
            assertEquals("A", row.get("group"));
            assertEquals(0, number(row, "scores"), 0.0);
            assertEquals(1, number(row, "pvals"));
            assertEquals(1, number(row, "pvals_adj"));
            if (row.get("names").equals("X")) assertEquals(.75, number(row, "pct_nz_reference"));
        }
    }

    @Test void topOneStillUsesAllGenesForBenjaminiHochberg() throws IOException {
        // Two equally significant genes and one constant. The signed ordering puts up first.
        String matrix = HEADER + "down\t0\t0\t2\t2\t2\t2\nup\t2\t2\t0\t0\t0\t0\n"
                + "flat\t0\t0\t0\t0\t0\t0\n";
        var rows = run(0, "top", matrix, CELLS, "--group", "A", "--top", "1", "--tie-correct", "true");
        assertEquals(1, rows.size());
        var up = rows.get(0);
        assertEquals("up", up.get("names"));
        assertEquals(Math.sqrt(5), number(up, "scores"), 1e-6);
        assertEquals(.0253473186774682, number(up, "pvals"), 1e-13);
        assertEquals(.0253473186774682 * 3 / 2, number(up, "pvals_adj"), 1e-13);
    }

    @Test void absoluteRankingRetainsSignAndAsIsAvoidsLogFoldChange() throws IOException {
        String matrix = HEADER + "flat\t1\t1\t1\t1\t1\t1\nlow\t-2\t-2\t0\t0\t0\t0\n";
        var rows = run(0, "abs", matrix, CELLS, "--group", "A", "--scale", "as-is",
                "--correction", "bonferroni", "--rankby-abs", "true", "--tie-correct", "true");
        var low = rows.get(0);
        assertEquals("low", low.get("names"));
        assertEquals(-Math.sqrt(5), number(low, "scores"), 1e-6);
        assertEquals(.0253473186774682 * 2, number(low, "pvals_adj"), 1e-13);
        assertEquals("NA", low.get("logfoldchanges"));
        assertEquals(1, number(low, "pct_nz_group"));
    }

    @Test void unsortedCoordinatesAndImplicitZerosMatchDenseForAllGroups() throws IOException {
        var dense = run(0, "dense", DENSE, CELLS);
        String sparse = MARKET + "3 6 11\n1 5 4\n3 6 1\n1 1 2\n3 3 1\n1 2 3\n"
                + "3 1 1\n3 4 1\n1 6 5\n3 2 1\n1 4 1\n3 5 1\n";
        var rows = run(0, "sparse", sparse, CELLS, "--genes", genes());
        assertEquals(9, rows.size());
        assertEquals(dense, rows);
    }

    @Test void duplicateCellAndRepeatedCoordinateFailWithoutMarkers() throws IOException {
        run(2, "duplicate", DENSE, CELLS.replace("b\tA", "a\tA"));
        run(2, "repeat", MARKET + "3 6 3\n1 1 1\n2 4 2\n1 1 1\n", CELLS, "--genes", genes());
    }

    @Test void missingMatrixSkipsWithoutPublishing() throws IOException {
        run(3, "missing", null, CELLS);
    }

    @Test void singletonTargetIsNotTestable() throws IOException {
        run(2, "singleton", DENSE, CELLS.replace("b\tA", "b\tC"), "--group", "A");
    }

    private static double number(Map<String,String> row, String field) {
        return Double.parseDouble(row.get(field));
    }

    private String genes() throws IOException {
        return Files.writeString(tmp.resolve("genes.tsv"), "gene\nX\nY\nZ\n").toString();
    }

    private List<Map<String,String>> run(int expected, String name, String matrix,
                                          String cells, String... extra) throws IOException {
        Path input = tmp.resolve(name + (matrix != null && matrix.startsWith("%%") ? ".mtx" : ".tsv"));
        if (matrix != null) Files.writeString(input, matrix);
        Path meta = Files.writeString(tmp.resolve(name + "-cells.tsv"), cells);
        Path out = tmp.resolve(name);
        var args = new ArrayList<>(List.of("wilcoxon", "--matrix", input.toString(),
                "--cells", meta.toString(), "--out", out.toString()));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int code = ScanpyWorkflowCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, log.toString(StandardCharsets.UTF_8));
        }
        if (expected != 0) {
            assertFalse(Files.exists(out.resolve(MARKERS)));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(expected == 3 ? "SKIP3" : "FAIL2"));
            assertTrue(Files.isRegularFile(out.resolve("analysis-status.json")));
            return List.of();
        }
        try (var reader = AnalysisFileSupport.open(out.resolve(MARKERS), "group", "names", "scores",
                "logfoldchanges", "pvals", "pvals_adj", "pct_nz_group", "pct_nz_reference")) {
            return reader.getRecords().stream().map(row -> row.toMap()).toList();
        }
    }
}
