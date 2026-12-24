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
import java.util.Set;
import java.util.stream.Collectors;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ScanpyScoreCliTest {
    @TempDir Path tmp;
    private static final String CELLS = "cell\tdonor\na\tA\nb\tA\nc\tA\nd\tB\ne\tB\n";
    // Every gene has mean 2. Minimum ranks put all four in the same bin.
    private static final String DENSE = "gene\ta\tb\tc\td\te\nT1\t6\t0\t0\t4\t0\n"
            + "T2\t0\t0\t6\t0\t4\nU\t2\t2\t2\t2\t2\nV\t0\t1\t2\t3\t4\n";
    private static final String SETS = "set\tgene\nfirst\tT1\nfirst\tT2\n";

    @Test void subtractsMeanOfDistinctControlsAndAggregatesCellScores() throws IOException {
        Path out = run(0, "donors", DENSE, CELLS, SETS, "--aggregate-by", "donor");
        var scores = scores(out);
        assertEquals(5, scores.size());
        double[] targets = {3, 0, 3, 2, 2};
        double[] controls = {1, 1.5, 2, 2.5, 3};
        for (int i = 0; i < 5; i++) {
            var row = find(scores, "first", "cell", "abcde".substring(i, i + 1));
            assertEquals(2, number(row, "n_targets"));
            assertEquals(2, number(row, "n_controls"));
            assertEquals(targets[i], number(row, "target_mean"));
            assertEquals(controls[i], number(row, "control_mean"));
            assertEquals(targets[i] - controls[i], number(row, "score"));
        }
        var selected = table(out, "controls", "set", "gene", "bin");
        assertEquals(2, selected.size());
        assertEquals(Set.of("U", "V"), selected.stream().map(r -> r.get("gene")).collect(Collectors.toSet()));
        var medians = table(out, "medians", "set", "group", "n_cells", "median");
        assertEquals(2, medians.size());
        var a = find(medians, "first", "group", "A");
        var b = find(medians, "first", "group", "B");
        assertEquals(3, number(a, "n_cells"));
        assertEquals(1, number(a, "median"));
        assertEquals(2, number(b, "n_cells"));
        assertEquals(-.75, number(b, "median"));
    }

    @Test void signaturesUseSeparateControlPoolsAndPreserveCellIdentities() throws IOException {
        var sets = SETS + "second\tU\n";
        var rows = scores(run(0, "many", DENSE, CELLS, sets, "--ctrl-as-ref", "false"));
        assertEquals(10, rows.size());
        assertEquals(2, number(find(rows, "first", "cell", "a"), "score"));
        var last = find(rows, "second", "cell", "e");
        assertEquals(3, number(last, "n_controls"));
        assertEquals(-2.0/3, number(last, "score"), 1e-14);
    }

    @Test void implicitZerosAndShuffledCoordinatesMatchDenseInput() throws IOException {
        String matrix = "%%MatrixMarket matrix coordinate integer general\n4 5 14\n"
                + "4 5 4\n1 4 4\n2 5 4\n2 3 6\n3 1 2\n3 4 2\n4 3 2\n3 5 2\n"
                + "1 1 6\n3 2 2\n4 2 1\n4 4 3\n3 3 2\n1 2 0\n";
        Path genes = Files.writeString(tmp.resolve("genes.tsv"), "gene\nT1\nT2\nU\nV\n");
        String reordered = "gene\te\td\tc\tb\ta\nT1\t0\t4\t0\t0\t6\nT2\t4\t0\t6\t0\t0\n"
                + "U\t2\t2\t2\t2\t2\nV\t4\t3\t2\t1\t0\n";
        var expected = scores(run(0, "dense", DENSE, CELLS, SETS));
        assertEquals(expected, scores(run(0, "sparse", matrix, CELLS, SETS, "--genes", genes.toString())));
        assertEquals(expected, scores(run(0, "reordered", reordered, CELLS, SETS)));
    }

    @Test void restrictedPoolRemovesOtherGenesFromControlsInAllEditions() throws IOException {
        Path pool = Files.writeString(tmp.resolve("pool.tsv"), "gene\nU\nT1\nT2\n");
        for (String version : List.of("1.9.1", "1.10.4", "1.13.0")) {
            Path out = run(0, "pool-" + version, DENSE, CELLS, SETS,
                    "--pool", pool.toString(), "--version", version, "--seed", "7");
            var row = find(scores(out), "first", "cell", "a");
            assertEquals(1, number(row, "n_controls"));
            assertEquals(1, number(row, "score"));
            assertEquals("U", table(out, "controls", "gene").get(0).get("gene"));
        }
    }

    @Test void missingSignatureGeneIsReportedAndDoesNotDiluteScores() throws IOException {
        Path out = run(0, "partial", DENSE, CELLS, SETS + "first\tunmeasured\n");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("unmeasured"));
        var row = find(scores(out), "first", "cell", "a");
        assertEquals(2, number(row, "n_targets"));
        assertEquals(2, number(row, "score"));
    }

    @Test void invalidSetOrPoolDoesNotPublishPartialResults() throws IOException {
        run(2, "badset", DENSE, CELLS, SETS + "empty\tabsent\n");
        Path pool = Files.writeString(tmp.resolve("restricted-pool.tsv"), "gene\nT1\nU\nV\n");
        run(2, "incomplete", DENSE, CELLS, SETS, "--pool", pool.toString());
        run(2, "nocontrol", DENSE, CELLS, SETS + "first\tU\nfirst\tV\n");
        run(2, "empty", DENSE, CELLS, "set\tgene\n");
    }

    @Test void disallowsInvalidInputsAndUnsupportedLegacyControlMode() throws IOException {
        run(2, "duplicate", DENSE, CELLS.replace("b\tA", "a\tA"), SETS);
        run(2, "badsize", DENSE, CELLS, SETS, "--ctrl-size", "0");
        run(2, "legacy", DENSE, CELLS, SETS, "--version", "1.9.1", "--ctrl-as-ref", "false");
        run(2, "missingcolumn", DENSE, CELLS, SETS, "--aggregate-by", "unknown");
    }

    @Test void explicitNanRequiresOptInAndChangesOnlyObservedDenominators() throws IOException {
        String expression = "gene\ta\tb\tc\td\te\n" + "T1\tNaN\t0\t4\t4\t0\nT2\t0\t0\t6\t0\t4\n"
                + "U\t2\t2\t2\t2\t2\nV\t0\t1\t2\t3\t4\n";
        run(2, "rejectNan", expression, CELLS, SETS);
        var out = run(0, "allowNan", expression, CELLS, SETS, "--missing", "omit");
        var row = find(scores(out), "first","cell","a");
        assertEquals(1, number(row,"n_targets"));
        assertEquals(-1, number(row,"score"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NaN"));
        run(2,"noTargetValue",expression.replace("T2\t0","T2\tNaN"),CELLS,SETS,"--missing","omit");
    }

    @Test void cycleRequiresBothSignaturesAndAutomaticControlSize() throws IOException {
        String sets = "set\tgene\nS\tT1\nG2M\tT2\n";
        run(2,"oneSet",DENSE,CELLS,SETS,"--cell-cycle","true");
        run(2,"manual",DENSE,CELLS,sets,"--cell-cycle","true","--ctrl-size","2");
        var out = run(0,"cycle",DENSE,CELLS,sets,"--cell-cycle","true","--ctrl-as-ref","false");
        assertEquals(5,table(out,"phases","cell","phase").size());
        assertEquals(2,table(out,"controls","set","gene").size());
    }

    @Test void unavailableMatrixIsSkipped() throws IOException {
        run(3, "missing", null, CELLS, SETS);
    }

    private static Map<String,String> find(List<Map<String,String>> rows, String set, String field, String value) {
        return rows.stream().filter(r -> set.equals(r.get("set")) && value.equals(r.get(field)))
                .findFirst().orElseThrow();
    }

    private static double number(Map<String,String> row, String field) {
        return Double.parseDouble(row.get(field));
    }

    private static List<Map<String,String>> scores(Path out) throws IOException {
        return table(out, "scores", "set", "cell", "score", "target_mean", "control_mean", "n_targets", "n_controls");
    }

    private static List<Map<String,String>> table(Path out, String file, String... columns) throws IOException {
        try (var reader = AnalysisFileSupport.open(out.resolve("results/" + file + ".tsv"), columns)) {
            return reader.getRecords().stream().map(row -> row.toMap()).toList();
        }
    }

    private Path run(int expected, String name, String matrix, String cells, String sets, String... extra)
            throws IOException {
        Path input = tmp.resolve(name + (matrix != null && matrix.startsWith("%%") ? ".mtx" : ".tsv"));
        if (matrix != null) Files.writeString(input, matrix);
        Path meta = Files.writeString(tmp.resolve(name + "-cells.tsv"), cells);
        Path signatures = Files.writeString(tmp.resolve(name + "-sets.tsv"), sets);
        Path out = tmp.resolve(name);
        var args = new ArrayList<>(List.of("score-genes", "--matrix", input.toString(),
                "--cells", meta.toString(), "--sets", signatures.toString(), "--out", out.toString(),
                "--n-bins", "2"));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int code = ScanpyWorkflowCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, log.toString(StandardCharsets.UTF_8));
        }
        if (expected != 0) {
            for (String file : List.of("scores", "controls", "medians"))
                assertFalse(Files.exists(out.resolve("results/" + file + ".tsv")));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(expected == 3 ? "SKIP3" : "FAIL2"));
            assertTrue(Files.isRegularFile(out.resolve("analysis-status.json")));
        }
        return out;
    }
}
