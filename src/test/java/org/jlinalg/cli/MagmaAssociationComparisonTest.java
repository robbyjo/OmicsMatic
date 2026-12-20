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
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MagmaAssociationComparisonTest {
    @TempDir Path dir;
    private int attempt;
    private static final String DESIGN = "factor\tpublished_factor\nA\tFirst\nB\tSecond\nC\tNA\n";
    private static final String RAW = "factor\tmode\tcell_type\ttest_direction\tp\n";
    private static final String LINEAR =
            "B\tlinear\tRed\ttwo sided\t0.025\n" +
            "A\tlinear\tBlue\ttwo sided\t0.01\n" +
            "C\tlinear\tRed\ttwo sided\t0.5\n" +
            "B\tlinear\tBlue\ttwo sided\t0.05\n" +
            "A\tlinear\tRed\ttwo sided\t0.01\n" +
            "C\tlinear\tBlue\ttwo sided\t0.6\n";
    private static final String OTHER =
            "A\tother\tRed\tpositive\t1\nA\tother\tBlue\tpositive\t1\n" +
            "B\tother\tRed\tpositive\t1\nB\tother\tBlue\tpositive\t1\n" +
            "C\tother\tRed\tpositive\t0\nC\tother\tBlue\tpositive\t1\n";
    private static final String KEYS = "stage\tdataset\tregion\tcell_class\tcell_type\tfactor\t";
    private static final String RED = "adult\tStudy\tTarget\tR\tRed\t";
    private static final String BLUE = "adult\tStudy\tTarget\tB\tBlue\t";
    private static final String MAGMA = KEYS + "fdr\n" +
            BLUE + "Second\t0.05\n" + RED + "First\t0.05\n" +
            RED + "Second\t0.03\n" + BLUE + "First\t0.02\n";
    private static final String EWCE = KEYS + "fdr\n" +
            RED + "First\t0.07\n" + BLUE + "First\t0.08\n" +
            BLUE + "Second\t0.01\n" + RED + "Second\t0\n";
    private static final String PUBLISHED = KEYS + "average_fdr\n" +
            BLUE + "Second\t0.03\n" + RED + "Second\t0.015\n" +
            BLUE + "First\t0.0499\n" + RED + "First\t0.06\n";

    @BeforeEach void inputs() throws IOException {
        write("design", DESIGN);
        write("tests", RAW + LINEAR + OTHER);
        write("magma", MAGMA);
        write("ewce", EWCE);
        write("published", PUBLISHED);
    }

    private String path(String name) { return dir.resolve(name + ".tsv").toString(); }
    private void write(String name, String text) throws IOException {
        Files.writeString(Path.of(path(name)), text);
    }

    private Path generic(int expected, String... extra) throws IOException {
        var options = new ArrayList<>(List.of("--design", path("design"), "--stage", "adult",
                "--dataset", "Study", "--region", "Target"));
        options.addAll(List.of(extra));
        return run(expected, options.toArray(String[]::new));
    }

    private Path run(int expected, String... options) throws IOException {
        Path out = dir.resolve("run-" + ++attempt);
        var args = new ArrayList<>(List.of("compare-associations", "--tests", path("tests"),
                "--magma", path("magma"), "--out", out.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int code = MagmaCelltypingCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, log.toString(StandardCharsets.UTF_8));
        }
        if (expected != 0) {
            String tag = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(StandardCharsets.UTF_8).contains(tag));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(tag));
            assertTrue(Files.readString(out.resolve("analysis-status.json")).contains(expected == 3 ? "skipped" : "failed"));
            assertFalse(Files.exists(out.resolve("associations.tsv")));
            assertFalse(Files.exists(out.resolve("summary.tsv")));
        }
        return out;
    }

    private static Map<List<String>,Map<String,String>> rows(Path out, String file, String... keys) throws IOException {
        var lines = Files.readAllLines(out.resolve(file));
        String[] header = lines.get(0).split("\t", -1);
        var table = new HashMap<List<String>,Map<String,String>>();
        for (String line : lines.subList(1, lines.size())) {
            var values = line.split("\t", -1);
            assertEquals(header.length, values.length);
            var row = new HashMap<String,String>();
            for (int i = 0; i < header.length; i++) assertNull(row.put(header[i], values[i]));
            var key = new ArrayList<String>();
            for (String k : keys) {
                assertTrue(row.containsKey(k), k);
                key.add(row.get(k));
            }
            assertNull(table.put(key, row), "Duplicate output key " + key);
        }
        return table;
    }

    private static Map<List<String>,Map<String,String>> associations(Path out) throws IOException {
        return rows(out, "associations.tsv", "mode", "factor", "cell_type");
    }

    private static Map<List<String>,Map<String,String>> summary(Path out) throws IOException {
        return rows(out, "summary.tsv", "mode", "family", "metric");
    }

    private static void counts(Map<String,String> row, int size, int both, int published, int rerun, int neither) {
        assertNotNull(row);
        assertEquals(size, Integer.parseInt(row.get("family_size")));
        assertEquals(both + published + rerun + neither, Integer.parseInt(row.get("compared")));
        assertEquals(both, Integer.parseInt(row.get("both_significant")));
        assertEquals(published, Integer.parseInt(row.get("published_only")));
        assertEquals(rerun, Integer.parseInt(row.get("reanalysis_only")));
        assertEquals(neither, Integer.parseInt(row.get("both_nonsignificant")));
    }

    private static void value(Map<String,String> row, String column, double expected) {
        assertNotNull(row);
        assertEquals(expected, Double.parseDouble(row.get(column)), Math.abs(expected) * 1e-12, column);
    }

    @Test void independentBhFamiliesIncludeTiesAndRetainNonfocalRows() throws IOException {
        Path out = generic(0);
        var table = associations(out);
        assertEquals(12, table.size());
        for (String cell : List.of("Red", "Blue")) {
            var row = table.get(List.of("linear", "A", cell));
            value(row, "p", 0.01);
            value(row, "bh_all", 0.03);
            value(row, "bh_focal", 0.02);
            assertEquals("First", row.get("published_factor"));
            value(table.get(List.of("other", "A", cell)), "bh_all", 1);
        }
        var nonfocal = table.get(List.of("linear", "C", "Red"));
        value(nonfocal, "bh_all", 0.6);
        value(table.get(List.of("other", "C", "Red")), "bh_all", 0);
        for (var field : List.of("bh_focal", "published_factor", "published_magma_fdr", "class_all", "class_focal"))
            assertEquals("NA", nonfocal.get(field), field);
        var report = summary(out);
        assertEquals(4, report.size());
        counts(report.get(List.of("linear", "all", "magma")), 6, 1, 1, 1, 1);
        counts(report.get(List.of("linear", "focal", "magma")), 4, 2, 0, 1, 1);
        counts(report.get(List.of("other", "all", "magma")), 6, 0, 2, 0, 2);
        counts(report.get(List.of("other", "focal", "magma")), 4, 0, 2, 0, 2);
    }

    @Test void selectionUsesTheFullStratumAndThresholdIsStrict() throws IOException {
        write("magma", MAGMA + "fetal\tStudy\tTarget\tR\tRed\tFirst\t0\n"
                + "adult\tOther\tTarget\tR\tRed\tFirst\t0\nadult\tStudy\tElsewhere\tR\tRed\tFirst\t0\n");
        var table = associations(generic(0));
        var red = table.get(List.of("linear", "A", "Red"));
        value(red, "published_magma_fdr", 0.05);
        assertEquals("reanalysis_only", red.get("class_all"));
        var second = table.get(List.of("linear", "B", "Red"));
        value(second, "bh_focal", 0.1 / 3);
        assertEquals("published_only", second.get("class_all"));
        assertEquals("both_significant", second.get("class_focal"));
        var boundary = table.get(List.of("linear", "B", "Blue"));
        value(boundary, "bh_focal", 0.05);
        assertEquals("both_nonsignificant", boundary.get("class_focal"));
        var report = summary(generic(0, "--alpha", "0.025"));
        counts(report.get(List.of("linear", "all", "magma")), 6, 0, 1, 0, 3);
        counts(report.get(List.of("linear", "focal", "magma")), 4, 1, 0, 1, 2);
    }

    @Test void joinsBothMethodsByKeyAndUsesThePrintedAverageForClassification() throws IOException {
        Path out = generic(0, "--ewce", path("ewce"), "--published", path("published"));
        var table = associations(out);
        var red = table.get(List.of("linear", "A", "Red"));
        value(red, "ewce_fdr", 0.07);
        value(red, "published_average", 0.06);
        value(red, "mean_all", 0.05);
        value(red, "mean_focal", 0.045);
        assertEquals("both_nonsignificant", red.get("mean_class_all"));
        assertEquals("reanalysis_only", red.get("mean_class_focal"));
        var blue = table.get(List.of("linear", "A", "Blue"));
        value(blue, "published_average", 0.0499);
        assertEquals("published_only", blue.get("mean_class_focal"));
        var extra = table.get(List.of("other", "C", "Blue"));
        for (var field : List.of("ewce_fdr", "published_average", "mean_all", "mean_focal", "mean_class_all", "mean_class_focal"))
            assertEquals("NA", extra.get(field), field);
        var report = summary(out);
        assertEquals(8, report.size());
        counts(report.get(List.of("linear", "all", "mean")), 6, 2, 1, 0, 1);
        counts(report.get(List.of("linear", "focal", "mean")), 4, 2, 1, 1, 0);
    }

    @Test void rejectsDuplicateOrIncompleteGridsAndInconsistentDirections() throws IOException {
        for (String body : List.of(
                LINEAR + OTHER + "B\tlinear\tRed\ttwo sided\t0.025\n",
                LINEAR + OTHER.replace("B\tother\tRed\tpositive\t1\n", ""),
                LINEAR.replace("C\tlinear\tRed\ttwo sided\t0.5\n", "")
                        .replace("C\tlinear\tBlue\ttwo sided\t0.6\n", ""),
                LINEAR.replace("B\tlinear\tRed", "D\tlinear\tRed"),
                LINEAR.replaceFirst("two sided", "negative"),
                LINEAR.replaceFirst("two sided", ""))) {
            write("tests", RAW + body);
            generic(2);
        }
    }

    @Test void rejectsInvalidProbabilitiesAndAlpha() throws IOException {
        for (String p : List.of("-0.001", "1.01", "NA", "NaN", "Infinity")) {
            write("tests", RAW + LINEAR.replace("0.025", p));
            generic(2);
        }
        write("tests", RAW + LINEAR);
        write("magma", MAGMA.replace("0.02", "NaN"));
        generic(2);
        write("magma", MAGMA);
        generic(2, "--alpha", "NaN");
        generic(2, "--alpha", "1.01");
    }

    @Test void rejectsAmbiguousDesignAndMissingOrDuplicatePublishedKeys() throws IOException {
        write("design", DESIGN + "A\tFirst\n");
        generic(2);
        write("design", DESIGN.replace("Second", "First"));
        generic(2);
        write("design", DESIGN);
        for (String text : List.of(MAGMA + RED + "First\t0.05\n",
                MAGMA.replace(RED + "First\t0.05\n", ""), MAGMA.replace("First", "first"))) {
            write("magma", text);
            generic(2);
        }
    }

    @Test void methodTablesMustArriveTogetherAndAgreeOnTheFullKey() throws IOException {
        generic(2, "--ewce", path("ewce"));
        generic(2, "--published", path("published"));
        write("ewce", EWCE.replace(RED, "adult\tStudy\tTarget\tWrong\tRed\t"));
        generic(2, "--ewce", path("ewce"), "--published", path("published"));
        write("ewce", EWCE);
        write("published", PUBLISHED.replace(BLUE + "Second\t0.03\n", ""));
        generic(2, "--ewce", path("ewce"), "--published", path("published"));
        write("published", PUBLISHED + BLUE + "First\t0.0499\n");
        generic(2, "--ewce", path("ewce"), "--published", path("published"));
    }

    @Test void missingFileLeavesDurableSkipWithoutResults() throws IOException {
        generic(3, "--ewce", path("not-present"), "--published", path("published"));
    }

    private void studyTables() throws IOException {
        Path source = Path.of("docs/literature/magma-celltyping");
        for (String name : List.of("ASSOCIATIONS", "MAGMA", "EWCE", "PUBLISHED"))
            write(name.equals("ASSOCIATIONS") ? "tests" : name.toLowerCase(java.util.Locale.ROOT),
                    Files.readString(source.resolve("STUDY-" + name + ".tsv")));
    }

    @Test void p035ReplaysRetainedAssociationsAcrossThreeModesAndBothFamilies() throws IOException {
        studyTables();
        Path out = run(0, "--profile", "p035", "--ewce", path("ewce"), "--published", path("published"));
        var table = associations(out);
        assertEquals(180, table.size());
        var first = table.get(List.of("linear_positive", "F2", "Astrocyte"));
        assertEquals("SB", first.get("published_factor"));
        value(first, "bh_all", 0.00201744);
        value(first, "bh_focal", 0.00100872);
        value(first, "published_magma_fdr", 1.1e-9);
        var report = summary(out);
        assertEquals(12, report.size());
        for (String family : List.of("all", "focal")) {
            int size = family.equals("all") ? 60 : 30;
            counts(report.get(List.of("linear_positive", family, "magma")), size, 8, 6, 6, 10);
            counts(report.get(List.of("linear_twosided", family, "magma")), size, 8, 6, 7, 9);
            counts(report.get(List.of("marker_default", family, "magma")), size, 3, 11, 0, 16);
            counts(report.get(List.of("linear_positive", family, "mean")), size, 2, 0, 0, 28);
            counts(report.get(List.of("linear_twosided", family, "mean")), size, 2, 0, 0, 28);
            counts(report.get(List.of("marker_default", family, "mean")), size, 1, 1, 0, 28);
        }
    }

    @Test void p035RejectsMixingProfileWithUserDesignOrStratum() throws IOException {
        studyTables();
        run(2, "--profile", "p035", "--design", path("design"));
        run(2, "--profile", "p035", "--stage", "adult");
        run(2, "--profile", "p035", "--dataset", "Siletti et al.");
        run(2, "--profile", "p035", "--region", "NonNeuronal");
    }

    @Test void p035VerifiesEveryStoredCorrectionColumnAgainstRecalculation() throws IOException {
        studyTables();
        var lines = Files.readAllLines(Path.of(path("tests")));
        String first = lines.get(1);
        for (int column : new int[]{9, 10, 11}) {
            var fields = first.split("\t", -1);
            fields[column] = "0.98";
            lines.set(1, String.join("\t", fields));
            Files.write(Path.of(path("tests")), lines);
            run(2, "--profile", "p035");
        }
    }
}
