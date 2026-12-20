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
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class SeuratGroupsCliTest {
    @TempDir Path tmp;
    private static final String CELLS = "cell\tclass\tdonor\nc\tX_Y\t1\nb\tX_Y\t2\nd\tQ\t1\na\tX_Y\t1\n";
    private static final String MATRIX = "gene\ta\tb\tc\td\nX\t1\t3\t2\t0\nY\t4\t5\t6\t7\n";
    private static final String MMT = "%%MatrixMarket matrix coordinate integer general\n%example\n2 4 7\n";
    private static final String TRIPLETS = "1 1 2\n2 1 6\n2 2 5\n1 2 3\n2 3 7\n1 4 1\n2 4 4\n";

    private String file(String name, String data) throws IOException {
        Path p = tmp.resolve(name);
        if (data == null) return p.toString();
        if (name.endsWith(".gz")) {
            try (var out = new GZIPOutputStream(Files.newOutputStream(p))) {
                out.write(data.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(p, data);
        return p.toString();
    }

    private String run(int code, String op, String by, String matrix, String meta, String... extra)
            throws IOException {
        var args = new ArrayList<>(List.of(op, "--matrix", file("input.gz", matrix),
                "--cells", file("meta", meta), "--group-by", by, "--out", tmp.resolve("out").toString()));
        args.addAll(List.of(extra));
        var buf = new ByteArrayOutputStream();
        try (var stream = new PrintStream(buf, true, StandardCharsets.UTF_8)) {
            int actual = SeuratGroupsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(code, actual, buf.toString());
        }
        assertFalse(Files.exists(tmp.resolve("out/work")));
        assertTrue(read("analysis-status.json").contains("\"exit_code\":" + code));
        if (code != 0) {
            assertTrue(read("WARNINGS.md").contains(code == 3 ? "SKIP3" : "FAIL2"));
            for (String f : List.of("counts.tsv", "eligibility.tsv", "groups.tsv", "dotplot.svg"))
                assertFalse(Files.exists(tmp.resolve("out").resolve(f)));
        }
        return buf.toString(StandardCharsets.UTF_8);
    }

    private String read(String name) throws IOException {
        return Files.readString(tmp.resolve("out").resolve(name));
    }

    @Test void aggregatesObservedInteractionsInDeclaredFieldOrder() throws IOException {
        String messages = run(0, "aggregate", "donor,class", MATRIX, CELLS);
        assertTrue(messages.contains("underscores"));
        assertEquals("gene\tg1_Q\tg1_X-Y\tg2_X-Y\nX\t0.0\t3.0\t3.0\nY\t7.0\t10.0\t5.0\n", read("counts.tsv"));
        assertTrue(read("groups.tsv").contains("g1_X-Y\t2\t1\tX_Y"));
        assertTrue(read("manifest.yaml").contains(FollowupSupport.hash(tmp.resolve("input.gz"))));
    }

    @Test void columnOrderedTripletsWithUnorderedRowsAndDeclaredFactorOrder() throws IOException {
        run(0, "aggregate", "class,donor", MMT + TRIPLETS, CELLS,
                "--genes", file("genes", "gene\nX\nY\n"),
                "--levels", file("levels", "field\tlevel\nclass\tX_Y\nclass\tQ\nclass\tunused\n"),
                "--features", file("features", "gene\nY\nX\n"));
        assertEquals("gene\tX-Y_1\tX-Y_2\tQ_1\nY\t10.0\t5.0\t7.0\nX\t3.0\t3.0\t0.0\n", read("counts.tsv"));
    }

    @Test void dataMeansAreLinearAndIncludeImplicitZeros() throws IOException {
        run(0, "average", "donor", MMT + TRIPLETS, CELLS, "--genes", file("genes", "gene\nX\nY\n"));
        String[] x = read("averages.tsv").lines().toList().get(1).split("\t");
        assertEquals((Math.expm1(2) + Math.expm1(1)) / 3, Double.parseDouble(x[1]), 1e-14);
        assertEquals(Math.expm1(3), Double.parseDouble(x[2]), 1e-14);
    }

    @Test void missingMetadataAndConstantFieldAreAudited() throws IOException {
        String msg = run(0, "average", "class", MATRIX.replace("X\t1", "X\t-1"),
                CELLS.replace("\tQ\t1", "\tNA\t1"), "--layer", "scale.data");
        assertTrue(msg.contains("Omitted 1"));
        assertTrue(msg.contains("one observed level"));
        String[] lines = read("averages.tsv").split("\n");
        assertEquals("gene\tall", lines[0]);
        assertEquals(4.0 / 3, Double.parseDouble(lines[1].split("\t")[1]), 1e-14);
    }

    @Test void dotplotPreservesUnmodifiedLabelsAndFeatureOrder() throws IOException {
        run(0, "dotplot", "class", MATRIX, CELLS, "--features", file("order","gene\nY\nX\n"), "--scale", "false");
        assertTrue(read("dotplot.svg").contains("X_Y"));
        var records = read("dots.tsv").lines().toList();
        assertEquals(5, records.size());
        assertTrue(records.get(1).startsWith("Y\tQ\t"));
        assertTrue(records.get(3).startsWith("Y\tX_Y\t"));
    }

    @Test void p187ThresholdIsInclusiveAndIgnoresCellNumber() throws IOException {
        var cells = new StringBuilder("cell\tcell_type\tdonor\n");
        var header = new StringBuilder("gene");
        var x = new StringBuilder("X");
        var y = new StringBuilder("Y");
        for (int i = 1; i <= 11; i++) {
            cells.append("c").append(i).append("\t").append(i == 11 ? "B cells" : "Hepatocytes").append("\t").append(i).append('\n');
            header.append("\tc").append(i);
            x.append("\t10");
            y.append(i == 10 ? "\t9" : "\t10");
        }
        String matrix = header + "\n" + x + "\n" + y + "\n";
        run(0, "aggregate", "cell_type,donor", matrix, cells.toString(), "--liver-filter", "true");
        assertTrue(read("groups.tsv").contains("B cells"));
        assertTrue(read("eligibility.tsv").contains("Hepatocytes\tX\t10\ttrue"));
        assertTrue(read("eligibility.tsv").contains("Hepatocytes\tY\t9\tfalse"));
        assertEquals(11, read("filtered.tsv").lines().count());
        assertFalse(read("filtered.tsv").contains("B cells"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"1 1 1\n1 1 2\n", "1 2 1\n1 1 1\n", "1 1 2\n", "3 1 1\n", "1 1 NaN\n", "1 1 -2\n"})
    void invalidSparseInputWithholdsResults(String body) throws IOException {
        run(2, "aggregate", "class", MMT.replace("2 4 7", "2 4 2") + body, CELLS,
                "--genes", file("rows", "gene\nX\nY\n"));
    }

    @Test void missingMetadataSkips() throws IOException {
        run(3, "aggregate", "class", MATRIX, null);
    }

    @Test void nameCollisionIsFatal() throws IOException {
        assertTrue(run(2, "aggregate", "class", MATRIX, CELLS.replace("\tQ\t", "\tX-Y\t")).contains("collision"));
    }

    @Test void mismatchBetweenCellListsFails() throws IOException {
        run(2, "average", "class", MATRIX.replace("\ta\t", "\tz\t"), CELLS);
    }

    @Test void absentFeatureIsNotDropped() throws IOException {
        run(2, "dotplot", "class", MATRIX, CELLS, "--features", file("features", "gene\nUnknown\n"));
    }

    @Test void invalidThresholdsWithholdEvenCompletedGroupOutputs() throws IOException {
        run(2, "dotplot", "class", MATRIX, CELLS, "--dot-min", "2");
    }

    @Test void clipAfterMissingPercentageFailsInSeurat() throws IOException {
        assertTrue(run(2, "dotplot", "class", MATRIX, CELLS, "--dot-min", ".1", "--scale-max", "80")
                .contains("Remove --scale-min"));
    }

    @Test void categoryWhitespaceCannotSilentlyCollapse() throws IOException {
        run(2, "aggregate", "class", MATRIX, CELLS.replace("\tQ\t", "\t X_Y\t"));
    }

    @Test void singleObservedFactorWithExtraDeclaredLevelsKeepsItsName() throws IOException {
        run(0, "aggregate", "class,donor", MATRIX, CELLS.replace("\t2\n", "\t1\n"),
                "--levels", file("declared", "field\tlevel\ndonor\t1\ndonor\t2\n"));
        assertTrue(read("counts.tsv").startsWith("gene\tQ_1\tX-Y_1\n"));
    }

    @Test void integerMatrixMarketRejectsFractionalValues() throws IOException {
        String msg = run(2, "aggregate", "class", MMT + TRIPLETS.replace("1 1 2", "1 1 2.1"), CELLS,
                "--genes", file("rows", "gene\nX\nY\n"));
        assertTrue(msg.contains("Fractional"));
    }

    @Test void repeatedValuesInUnequalGroupsDoNotBecomeContrastingColors() throws IOException {
        var header = new StringBuilder("gene");
        var values = new StringBuilder("uniform");
        var cells = new StringBuilder("cell\tgroup\n");
        for (int i = 0; i <= 100; i++) {
            header.append("\tc").append(i);
            cells.append("c").append(i).append(i == 0 ? "\tsmall\n" : "\tlarge\n");
            values.append('\t').append(Math.log1p(.1));
        }
        run(0, "dotplot", "group", header + "\n" + values + "\n", cells.toString());
        assertEquals(2, read("dots.tsv").lines().filter(line -> line.endsWith("\tNaN")).count());
    }
}
