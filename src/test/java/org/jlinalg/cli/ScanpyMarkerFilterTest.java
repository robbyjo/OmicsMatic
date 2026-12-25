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
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ScanpyMarkerFilterTest {
    @TempDir Path tmp;
    private static final String CELLS = "cell\tgroup\na\tA\nb\tA\nc\tA\nd\tA\n"
            + "e\tB\nf\tB\ng\tB\nh\tB\ni\tC\nj\tC\nk\tC\nl\tC\n";
    private static final String HEADER = "gene\ta\tb\tc\td\te\tf\tg\th\ti\tj\tk\tl\n";
    private static final String UP = "up\t2\t2\t2\t2\t0\t0\t0\t0\t0\t0\t0\t0\n";
    private static final String INSIDE = "inside\t4\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\n";
    private static final String OUTSIDE = "outside\t3\t3\t3\t3\t0\t0\t0\t0\t1\t1\t1\t1\n";
    private static final String DOWN = "down\t0.1\t0.1\t0.1\t0.1\t8\t8\t8\t0\t0\t0\t0\t0\n";

    @Test void detectionBoundariesAreStrictAndMaskOnlyNames() throws IOException {
        String genes = UP + INSIDE + OUTSIDE;
        Path plain = run(0, genes);
        assertFalse(Files.exists(plain.resolve("selected-markers.tsv")));
        Path filtered = run(0, genes, "--filter-markers", "scanpy");
        assertArrayEquals(Files.readAllBytes(plain.resolve("markers.tsv")),
                Files.readAllBytes(filtered.resolve("markers.tsv")));
        var raw = rows(plain, "markers.tsv");
        var masked = rows(filtered, "filtered-markers.tsv");
        var audit = rows(filtered, "marker-filter.tsv");
        assertEquals(3, raw.size());
        assertEquals(raw.size(), masked.size());
        assertEquals(raw.size(), audit.size());
        for (int i = 0; i < raw.size(); i++) {
            var expected = new HashMap<>(raw.get(i));
            String name = expected.get("names");
            assertEquals("A", audit.get(i).get("group"));
            assertEquals(i + 1, Integer.parseInt(audit.get(i).get("rank")));
            assertEquals(name, audit.get(i).get("gene"));
            if (name.equals("inside")) assertEquals(.25, number(expected, "pct_nz_group"));
            if (name.equals("outside")) assertEquals(.5, number(expected, "pct_nz_reference"));
            assertTrue(number(expected, "logfoldchanges") > 1);
            if (!name.equals("up")) expected.put("names", "");
            assertEquals(expected, masked.get(i));
        }
        assertEquals(List.of("up"), selected(filtered));
        Path relaxed = run(0, genes, "--filter-markers", "scanpy",
                "--min-in-group-fraction", "0.24", "--max-out-group-fraction", "0.51");
        assertEquals(raw, rows(relaxed, "selected-markers.tsv"));
    }

    @Test void foldThresholdUsesTheStoredSinglePrecisionValue() throws IOException {
        // The target is 75% nonzero and the complement is 50% nonzero.
        // Means 1 and 0.5 in base 2 give a nonintegral log2 ratio rounded for reporting.
        String gene = "ratio\t2\t1\t1\t0\t1\t1\t1\t1\t0\t0\t0\t0\n";
        Path plain = run(0, gene, "--log-base", "2");
        var row = rows(plain, "markers.tsv").get(0);
        double fc = number(row, "logfoldchanges");
        assertEquals(1.2715533, fc, 1e-6);
        for (double threshold : new double[]{fc, Math.nextDown((float)fc)}) {
            var filtered = run(0, gene, "--log-base", "2", "--filter-markers", "scanpy",
                    "--max-out-group-fraction", "0.8", "--min-fold-change", Double.toString(threshold));
            assertEquals(threshold == fc ? List.of() : List.of("ratio"), selected(filtered));
        }
    }

    @Test void absoluteComparisonPreservesTheReportedSignAndStillChecksDetection() throws IOException {
        String genes = DOWN + "silent\t0\t0\t0\t0\t8\t8\t0\t0\t0\t0\t0\t0\n";
        assertEquals(List.of(), selected(run(0, genes, "--filter-markers", "scanpy")));
        Path abs = run(0, genes, "--filter-markers", "scanpy", "--compare-abs", "true");
        assertEquals(List.of("down"), selected(abs));
        var down = rows(abs, "selected-markers.tsv").get(0);
        assertTrue(number(down, "logfoldchanges") < -1);
        assertTrue(rows(abs, "markers.tsv").contains(down));
    }

    @Test void namedReferenceRanksPairsButScanpyFiltersAgainstAllOtherCells() throws IOException {
        String genes = UP + OUTSIDE + "reverse\t2\t2\t2\t2\t0\t0\t0\t0\t20\t0\t0\t0\n";
        Path scanpy = run(0, genes, "--reference", "B", "--filter-markers", "scanpy");
        for (var row : rows(scanpy, "markers.tsv")) {
            assertEquals(0, number(row, "pct_nz_reference"));
            assertTrue(number(row, "logfoldchanges") > 1);
        }
        // C makes 'outside' reach exactly 50% detection and reverses the fold for 'reverse'.
        assertEquals(List.of("up"), selected(scanpy));
        Path paired = run(0, genes, "--reference", "B", "--filter-markers", "cutoffs",
                "--min-fold-change", "1", "--p-column", "raw", "--max-p", "0.05");
        assertEquals(rows(scanpy, "markers.tsv"), rows(paired, "selected-markers.tsv"));
    }

    @Test void rawAndAdjustedCutoffsUseTheWholeFamilyBeforeTopSelection() throws IOException {
        StringBuilder family = new StringBuilder(UP);
        for (int i = 0; i < 9; i++) family.append("null").append(i).append("\t0".repeat(12)).append('\n');
        String genes = family.toString();
        Path raw = cutoffs(genes, "raw", "0.05");
        assertEquals(List.of("up"), selected(raw));
        var top = rows(raw, "markers.tsv").get(0);
        assertTrue(number(top, "pvals") < .05);
        assertTrue(number(top, "pvals_adj") > .05);
        assertEquals(List.of(), selected(cutoffs(genes, "adjusted", "0.05")));
        assertEquals(List.of(), selected(cutoffs(genes, "raw", top.get("pvals"))));
        assertEquals(List.of(), selected(cutoffs(genes, "adjusted", top.get("pvals_adj"))));
    }

    @Test void rejectingTopHitDoesNotPullInTheRunnerUp() throws IOException {
        String genes = "ubiquitous\t4\t4\t4\t4\t1\t1\t1\t1\t1\t1\t1\t1\n"
                + "specific\t2\t2\t2\t0\t0\t0\t0\t0\t0\t0\t0\t0\n";
        assertEquals(List.of("specific"), selected(run(0, genes, "--filter-markers", "scanpy")));
        Path top = run(0, genes, "--filter-markers", "scanpy", "--top", "1");
        assertEquals("ubiquitous", rows(top, "markers.tsv").get(0).get("names"));
        assertEquals("", rows(top, "filtered-markers.tsv").get(0).get("names"));
        assertTrue(selected(top).isEmpty());
        assertEquals(1, Files.readAllLines(top.resolve("selected-markers.tsv")).size());
        String warnings = Files.readString(top.getParent().resolve("WARNINGS.md"));
        assertTrue(warnings.matches("(?is).*(no (markers|genes)|zero (markers|genes)|0 (markers|genes)).*"), warnings);
    }

    @Test void cutoffsUsePairStatisticsWithoutDetectionGates() throws IOException {
        String gene = "lower\t1\t1\t1\t1\t3\t3\t3\t3\t3\t3\t3\t3\n";
        assertTrue(selected(cutoffs(gene, "adjusted", "0.05")).isEmpty());
        var abs = run(0, gene, "--filter-markers", "cutoffs", "--min-fold-change", "0.25",
                "--p-column", "adjusted", "--max-p", "0.05", "--compare-abs", "true");
        assertEquals(List.of("lower"), selected(abs));
        var row = rows(abs, "selected-markers.tsv").get(0);
        assertEquals(1, number(row, "pct_nz_reference"));
        assertTrue(number(row, "logfoldchanges") < 0);
    }

    @Test void inconsistentModesAndMissingCutoffsFailWithoutPublishing() throws IOException {
        for (String options : List.of("--filter-markers unknown", "--compare-abs true",
                "--min-in-group-fraction 0.1", "--max-p 0.1", "--p-column raw", "--min-fold-change 0.25",
                "--filter-markers scanpy --scale as-is", "--filter-markers scanpy --max-p 0.05",
                "--filter-markers scanpy --p-column raw", "--filter-markers scanpy --min-in-group-fraction -0.1",
                "--filter-markers scanpy --max-out-group-fraction 1.1", "--filter-markers scanpy --min-fold-change NaN",
                "--filter-markers cutoffs --min-fold-change 0.25 --max-p 0.05",
                "--filter-markers cutoffs --min-fold-change 0.25 --p-column adjusted",
                "--filter-markers cutoffs --max-p 0.05 --p-column raw",
                "--filter-markers cutoffs --min-fold-change 0.25 --max-p 0.05 --p-column other",
                "--filter-markers cutoffs --min-fold-change 0.25 --max-p 1.1 --p-column raw",
                "--filter-markers cutoffs --min-fold-change 0.25 --max-p 0.05 --p-column raw --scale as-is",
                "--filter-markers cutoffs --min-fold-change 0.25 --max-p 0.05 --p-column raw --max-out-group-fraction 1"))
            run(2, UP, options.split(" "));
    }

    private Path cutoffs(String genes, String column, String p) throws IOException {
        return run(0, genes, "--top", "1", "--filter-markers", "cutoffs",
                "--min-fold-change", "0.25", "--p-column", column, "--max-p", p);
    }

    private static double number(Map<String,String> row, String key) {
        return Double.parseDouble(row.get(key));
    }

    private static List<String> selected(Path results) throws IOException {
        return rows(results, "selected-markers.tsv").stream().map(r -> r.get("names")).toList();
    }

    private static List<Map<String,String>> rows(Path results, String file) throws IOException {
        try (var reader = AnalysisFileSupport.open(results.resolve(file), "group")) {
            return reader.getRecords().stream().map(row -> row.toMap()).toList();
        }
    }

    private Path run(int expected, String genes, String... extra) throws IOException {
        Path dir = Files.createTempDirectory(tmp, "filter");
        var matrix = Files.writeString(dir.resolve("expression.tsv"), HEADER + genes);
        var cells = Files.writeString(dir.resolve("cells.tsv"), CELLS);
        Path out = dir.resolve("run");
        var args = new ArrayList<>(List.of("wilcoxon", "--matrix", matrix.toString(),
                "--cells", cells.toString(), "--out", out.toString(), "--group", "A"));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int code = ScanpyWorkflowCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, () -> args + "\n" + log.toString(StandardCharsets.UTF_8));
        }
        Path results = out.resolve("results");
        if (expected != 0) {
            assertFalse(Files.exists(results));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("FAIL2"));
            assertTrue(Files.isRegularFile(out.resolve("analysis-status.json")));
        }
        return results;
    }
}
