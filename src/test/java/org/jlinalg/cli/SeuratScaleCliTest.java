/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class SeuratScaleCliTest {
    @TempDir Path dir;
    private int trial;
    private static final String EXPRESSION = "cell g h\n01 3 2\n1 3 7\nz 5 8\na 9 5\n";
    private static final String META = "cell x\nz 2\n01 0\na 3\n1 1\n";
    private static final String IDS = "01 1 z a";
    private static final double EPS = 1e-11;

    private String input(String text) throws IOException {
        return Files.writeString(Files.createTempFile(dir, "scale data ", ".tsv"),
                text.replace(' ', '\t')).toString();
    }

    private Path run(int expected, String expression, String... options) throws IOException {
        Path out = dir.resolve("analysis " + (++trial));
        String data = expression == null ? dir.resolve("missing.tsv").toString() : input(expression);
        var args = new ArrayList<>(List.of("scale", "--expression", data, "--out", out.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, SeuratGroupsCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        for (String name : List.of("scaled.tsv", "residuals.tsv"))
            assertEquals(expected == 0, Files.isRegularFile(out.resolve(name)), name);
        if (expected != 0) {
            String code = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(code), log::toString);
            String warnings = Files.readString(out.resolve("WARNINGS.md"));
            assertTrue(warnings.contains(code), warnings);
            if (expected == 3) assertTrue(warnings.contains("Restore"), warnings);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        return out;
    }

    private static void check(Path out, String table, String genes, String ids, double[][] values) throws IOException {
        List<String> lines = Files.readAllLines(out.resolve(table + ".tsv"));
        String[] cells = ids.split(" ");
        assertEquals("cell\t" + genes.replace(' ', '\t'), lines.get(0));
        assertEquals(cells.length, values.length);
        assertEquals(cells.length + 1, lines.size());
        for (int i = 0; i < cells.length; i++) {
            String[] row = lines.get(i+1).split("\t", -1);
            assertEquals(cells[i], row[0]);
            assertEquals(values[i].length + 1, row.length);
            for (int g = 0; g < values[i].length; g++)
                assertEquals(values[i][g], Double.parseDouble(row[g+1]), EPS, lines.get(i+1));
        }
    }

    @Test void selectsInRequestedOrderAndClipsOnlyThePositiveTail() throws IOException {
        String data = "cell up zero unused down\n01 0 0 5 4\n1 0 0 2 4\nz 0 0 4 4\na 4 0 0 0\n";
        Path out = run(0, data, "--features", input("gene\ndown\nzero\nup\n"), "--scale-max", "1");
        check(out, "residuals", "down zero up", IDS, new double[][]{{4,0,0},{4,0,0},{4,0,0},{0,0,4}});
        // Sample SD is two for each varying feature. The lower tail remains at -1.5.
        check(out, "scaled", "down zero up", IDS, new double[][]{{.5,0,-.5},{.5,0,-.5},{.5,0,-.5},{-1.5,0,1}});
    }

    @Test void defaultCapIsTenAndInfDisablesIt() throws IOException {
        var text = new StringBuilder("cell positive negative\n");
        for (int i = 0; i < 121; i++)
            text.append("c").append(i).append(i == 0 ? " 1 0\n" : " 0 1\n");
        for (boolean unbounded : new boolean[]{false,true}) {
            Path out = unbounded ? run(0, text.toString(), "--scale-max", "Inf") : run(0, text.toString());
            String[] first = Files.readAllLines(out.resolve("scaled.tsv")).get(1).split("\t");
            assertEquals("c0", first[0]);
            assertEquals(unbounded ? 120.0/11 : 10, Double.parseDouble(first[1]), EPS);
            assertEquals(-120.0/11, Double.parseDouble(first[2]), EPS);
        }
    }

    @Test void centersSignedInputWithoutScalingAndLeavesResidualsUntouched() throws IOException {
        Path out = run(0, "cell g flat\na -5 2\nb -2 2\nc 1 2\n", "--scale", "false", "--center", "true");
        check(out, "residuals", "g flat", "a b c", new double[][]{{-5,2},{-2,2},{1,2}});
        check(out, "scaled", "g flat", "a b c", new double[][]{{-3,0},{0,0},{3,0}});
    }

    @Test void joinsMetadataByExactCellAndUsesSampleSdAfterRegression() throws IOException {
        Path out = run(0, EXPRESSION, "--metadata", input(META), "--regress", "x");
        // g = 2 + 2x + e, h = 4 + x - 2e. The vector e is orthogonal to both design columns.
        check(out, "residuals", "g h", IDS, new double[][]{{1,-2},{-1,2},{-1,2},{1,-2}});
        double s = Math.sqrt(3.0/4);
        check(out, "scaled", "g h", IDS, new double[][]{{s,-s},{-s,s},{-s,s},{s,-s}});
    }

    @Test void regressesNumericAndCategoricalColumnsTogether() throws IOException {
        String meta = "cell x group\nc 0 B\nf 1 C\ne 0 C\nd 1 B\nb 1 A\na 0 A\n";
        String data = "cell g\na 4\nb 4\nc 11\nd 9\ne 2\nf 10\n";
        // Group intercepts 3, 9 and 5 with a common slope of two.
        Path out = run(0, data, "--metadata", input(meta), "--regress", "x,group", "--factors", "group");
        check(out, "residuals", "g", "a b c d e f", new double[][]{{1},{-1},{2},{-2},{-3},{3}});
        run(2, data, "--metadata", input(meta), "--regress", "x,group");
    }

    @Test void fitsAndScalesEachSplitSeparatelyAndRestoresInterleavedCellOrder() throws IOException {
        String data = "cell g\na 11\nd 18\nb 10\ne 21\nc 15\nf 12\n";
        String meta = "cell batch x\ne A 1\na Z 0\nf A 2\nd A 0\nc Z 2\nb Z 1\n";
        Path out = run(0, data, "--metadata", input(meta), "--regress", "x", "--split-by", "batch");
        // Z follows 10 + 2x. A follows 20 - 3x with twice the residual SD.
        check(out, "residuals", "g", "a d b e c f", new double[][]{{1},{-2},{-2},{4},{1},{-2}});
        double s = 1 / Math.sqrt(3);
        check(out, "scaled", "g", "a d b e c f", new double[][]{{s},{-s},{-2*s},{2*s},{s},{-s}});
    }

    @Test void umiShiftsEachResidualFeatureToZeroBeforeLog1p() throws IOException {
        Path out = run(0, EXPRESSION, "--metadata", input(META), "--regress", "x",
                "--use-umi", "true", "--center", "false", "--scale", "false");
        double g = Math.log(3), h = Math.log(5);
        double[][] shifted = {{g,0},{0,h},{0,h},{g,0}};
        check(out, "residuals", "g h", IDS, shifted);
        check(out, "scaled", "g h", IDS, shifted);
        run(2, EXPRESSION, "--use-umi", "true");
        run(2, EXPRESSION.replace("01 3", "01 -3"), "--metadata", input(META), "--regress", "x", "--use-umi", "true");
    }

    @Test void rankDeficiencyWarnsAndRetainsTheEstimableProjection() throws IOException {
        String meta = "cell x twice\n01 0 0\n1 1 2\nz 2 4\na 3 6\n";
        Path out = run(0, EXPRESSION, "--metadata", input(meta), "--regress", "x,twice");
        check(out, "residuals", "g h", IDS, new double[][]{{1,-2},{-1,2},{-1,2},{1,-2}});
        String warning = Files.readString(out.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT);
        assertTrue(warning.matches("(?s).*(rank|collinear|dependent|redundant|aliased|singular).*"), warning);
    }

    @Test void saturationInOneSplitWithholdsAllTables() throws IOException {
        String data = "cell g\na 11\nb 10\nc 15\nd 4\ne 7\n";
        String meta = "cell batch x\na A 0\nb A 1\nc A 2\nd B 0\ne B 1\n";
        run(2, data, "--metadata", input(meta), "--regress", "x", "--split-by", "batch");
    }

    @Test void rejectsMissingExtraDuplicateOrInvalidMetadata() throws IOException {
        for (String text : List.of(META.replace("01 0\n",""), META + "extra 4\n", META + "01 0\n",
                META.replace("z 2", "z NaN"), META.replace("z 2", "z Inf"), META.replace("z 2", "z ")))
            run(2, EXPRESSION, "--metadata", input(text), "--regress", "x");
        run(2, EXPRESSION, "--metadata", input(META), "--regress", "missing");
    }

    @Test void rejectsMalformedExpressionAndFeatureRequests() throws IOException {
        for (String data : List.of(EXPRESSION.replace("cell", "barcode"), EXPRESSION + "a 5 1\n",
                EXPRESSION.replace("g h", "g g"), EXPRESSION.replace("a 9 5", "a 9"),
                EXPRESSION.replace("a 9", "a NaN"), EXPRESSION.replace("a 9", "a -Inf")))
            run(2, data);
        for (String features : List.of("gene\ng\ng\n", "gene\ng\nunknown\n", "gene\tother\ng\t1\n"))
            run(2, EXPRESSION, "--features", input(features));
    }

    @Test void missingInputsSkipAllDependentResults() throws IOException {
        String absent = dir.resolve("absent.tsv").toString();
        run(3, null);
        run(3, EXPRESSION, "--features", absent);
        run(3, EXPRESSION, "--metadata", absent, "--regress", "x");
    }
}
