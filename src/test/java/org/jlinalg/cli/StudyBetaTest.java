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
import java.util.Collections;
import java.util.List;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/** Synthetic designs checked against R 4.6.1, betareg 3.2-6 with default links. */
final class StudyBetaTest {
    private static final String WGS = """
            Sample\tSampleType\tTissue\tPatient\tEscape\tPurity\tPropBurden
            s01\tBulk\tCancer\tC531\tNo\t.2\t.36
            s02\tGland\tCancer\tC531\tWeak\t.3\t.52
            s03\tBulk\tAdenoma\tC531\tYes\t.4\t.29
            s04\tGland\tAdenoma\tC531\tNo\t.5\t.45
            s05\tBulk\tCancer\tC531\tWeak\t.6\t.40
            s06\tGland\tCancer\tC531\tYes\t.7\t.61
            s07\tGland\tAdenoma\tC518\tYes\t.9\t.38
            s08\tBulk\tAdenoma\tC518\tNo\t.8\t.27
            s09\tGland\tCancer\tC518\tWeak\t.7\t.46
            s10\tBulk\tCancer\tC518\tYes\t.3\t.24
            s11\tGland\tCancer\tC518\tNo\t.4\t.29
            s12\tBulk\tAdenoma\tC518\tWeak\t.5\t.32
            s13\tGland\tCancer\tC519\tNo\t.2\t.64
            s14\tBulk\tAdenoma\tC519\tYes\t.3\t.49
            s15\tGland\tAdenoma\tC519\tWeak\t.4\t.67
            s16\tBulk\tAdenoma\tC519\tNo\t.5\t.48
            s17\tGland\tCancer\tC519\tYes\t.8\t.62
            s18\tBulk\tCancer\tC519\tWeak\t.7\t.71
            """;
    @TempDir Path dir;
    private int attempt;

    private Path run(int expected, String data, String... options) throws IOException {
        String name = "run" + ++attempt;
        Path input = dir.resolve(name + ".tsv"), out = dir.resolve(name);
        if (data != null) Files.writeString(input, data);
        var args = new ArrayList<>(List.of("betareg", "--input", input.toString(), "--out", out.toString()));
        Collections.addAll(args, options);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            int actual = StudyRegressionCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, actual, log.toString(UTF_8));
        }
        if (expected != 0) {
            assertTrue(log.toString(UTF_8).contains(expected == 3 ? "SKIP3" : "FAIL2"), log.toString(UTF_8));
            for (String file : List.of("coefficients.tsv", "estimates.tsv", "extremes.tsv"))
                assertFalse(Files.exists(out.resolve(file)), file);
        }
        assertFalse(Files.exists(out.resolve("work")));
        return out;
    }

    private static List<CSVRecord> read(Path out, String name) throws IOException {
        try (var reader = Files.newBufferedReader(out.resolve(name + ".tsv"));
             var parser = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(reader)) {
            return parser.getRecords();
        }
    }

    private static CSVRecord find(List<CSVRecord> rows, String column, String value) {
        var hits = rows.stream().filter(r -> value.equals(r.get(column))).toList();
        assertEquals(1, hits.size(), column + "=" + value);
        return hits.get(0);
    }

    private static void check(CSVRecord row, String key, double expected) {
        assertEquals(expected, Double.parseDouble(row.get(key)), Math.abs(expected) * 2e-6 + 1e-9, key);
    }

    private static void extrema(Path out, String prefix, double minimum, double maximum) throws IOException {
        var rows = read(out, "extremes");
        assertEquals(2, rows.size());
        var low = find(rows, "position", "min");
        var high = find(rows, "position", "max");
        assertEquals(prefix + "C518", low.get("term"));
        assertEquals(prefix + "C519", high.get("term"));
        check(low, "estimate", minimum);
        check(high, "estimate", maximum);
    }

    @Test void wgsUsesPatientAndTissueReferencesAndReportsWaldInference() throws IOException {
        Path out = run(0, WGS, "--profile", "wgs");
        var rows = read(out, "coefficients");
        assertEquals(9, rows.size());
        check(find(rows, "term", "(Intercept)"), "estimate", -.804198342845379);
        var gland = find(rows, "term", "SampleTypeGland");
        assertEquals("mean", gland.get("component"));
        check(gland, "estimate", .437093959647866);
        check(gland, "se", .086820356034463);
        check(gland, "z", 5.034464031388725);
        check(gland, "p", 4.79187637191257e-7);
        check(gland, "lower", .266929188695374);
        check(gland, "upper", .607258730600358);
        check(find(rows, "term", "TissueAdenoma"), "p", .056777716938006);
        check(find(rows, "term", "EscapeWeak"), "estimate", .323300763381007);
        check(find(rows, "term", "EscapeYes"), "estimate", .0191853946274414);
        check(find(rows, "term", "Purity"), "estimate", .607723790998358);
        var phi = find(rows, "term", "(phi)");
        assertEquals("precision", phi.get("component"));
        check(phi, "estimate", 140.836933209448);
        check(phi, "se", 46.791288022724);
        extrema(out, "Patient=", -.545827716184318, .688414120944844);
        var estimates = read(out, "estimates");
        assertEquals(18, estimates.size());
        var first = find(estimates, "id", "s01");
        check(first, "observed", .36);
        check(first, "fitted", .335669307562550);
        check(first, "precision", 140.836933209448);
    }

    private static String ffpe() {
        // Include a decoy Patient column and an entirely missing unused field.
        var data = new StringBuilder("Sample\tSampleType\tPatientEPICC\tPatient\tPurity\tPropBurden\tunused\n");
        for (String line : WGS.lines().skip(1).toList()) {
            String[] row = line.split("\t");
            String type = switch (row[4]) {
                case "No" -> "superficial";
                case "Weak" -> "invasive";
                case "Yes" -> "node";
                default -> throw new AssertionError(line);
            };
            data.append(String.join("\t", row[0], type, row[3], "other", row[5], row[6], "NA")).append('\n');
        }
        return data.toString();
    }

    @Test void ffpeUsesPatientEpiccAndOmitsOnlyIncompleteModelRowsWithWarning() throws IOException {
        String extra = "skip1\tnode\tC531\tother\t.6\tNA\tNA\n"
                + "skip2\tsuperficial\tC519\tother\tNaN\t.43\tNA\n"
                + "skip3\tinvasive\tC518\tother\t\t.39\tNA\n";
        Path out = run(0, ffpe() + extra, "--profile", "ffpe");
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("completed-with-warnings"));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
        var rows = read(out, "coefficients");
        assertEquals(7, rows.size());
        check(find(rows, "term", "SampleTypeinvasive"), "estimate", .332934211760614);
        check(find(rows, "term", "SampleTypenode"), "estimate", -.010790075823909);
        check(find(rows, "term", "Purity"), "p", .050186704765242);
        check(find(rows, "term", "(phi)"), "estimate", 46.283822931677);
        extrema(out, "Patient=", -.580238132609088, .640160051700686);
        var estimates = read(out, "estimates");
        assertEquals(18, estimates.size());
        assertTrue(estimates.stream().noneMatch(r -> r.get("id").startsWith("skip")));
        check(find(estimates, "id", "s01"), "fitted", .367912329513341);
    }

    @Test void customFactorReferencesAndIdsUseTheSameRegression() throws IOException {
        String data = WGS.replace("Sample\tSampleType\tTissue\tPatient\tEscape\tPurity\tPropBurden",
                "id\tsample\tTissue\tpatient\tEscape\tx\ty");
        Path out = run(0, data, "--response", "y", "--terms", "sample,patient,x",
                "--factors", "sample,patient", "--references", "sample=Bulk,patient=C531",
                "--extremes", "patient", "--id", "id");
        var rows = read(out, "coefficients");
        assertEquals(6, rows.size());
        check(find(rows, "term", "sampleGland"), "estimate", .466767968050595);
        check(find(rows, "term", "x"), "estimate", .644696063271211);
        check(find(rows, "term", "(phi)"), "estimate", 66.6542776160443);
        extrema(out, "patient", -.579500468934367, .654729975094029);
        check(find(read(out, "estimates"), "id", "s02"), "fitted", .471223992283277);
    }

    @Test void invalidObservationsOrUnidentifiableDesignsFailWithoutOutput() throws IOException {
        for (String bad : List.of("0", "1", "-0.01", "Infinity", "invalid"))
            run(2, WGS.replace("\t.36\n", "\t" + bad + "\n"), "--profile", "wgs");
        run(2, WGS.replace("\t.2\t.36", "\tbad\t.36"), "--profile", "wgs");
        run(2, WGS, "--response", "PropBurden", "--terms", "Patient,Purity",
                "--factors", "Patient", "--references", "Patient=unknown");
        run(2, "y\tx\tu\n.2\t1\t2\n.6\t2\t4\n.4\t3\t6\n.8\t4\t8\n.5\t5\t10\n",
                "--response", "y", "--terms", "x,u");
    }

    @Test void absentProfileColumnsFailAndUnavailableInputIsSkipped() throws IOException {
        run(2, WGS.replace("PropBurden", "unknown"), "--profile", "wgs");
        run(2, WGS, "--profile", "ffpe");
        run(3, null, "--profile", "wgs");
    }

    @Test void boundaryFitRequiresExplicitModeAndAvailableRuntime() throws IOException {
        String points = WGS.replace("\t.36\n", "\t0\n");
        run(3, points, "--profile", "wgs", "--boundary", "xbetax", "--rscript", "unavailable-Rscript-study-tool");
        run(2, points, "--profile", "wgs", "--boundary", "unknown");
        run(2, points, "--profile", "wgs", "--library", "unused");
        Path out = run(0, WGS, "--profile", "wgs", "--boundary", "xbetax", "--rscript", "unavailable-Rscript-study-tool");
        assertFalse(Files.exists(out.resolve("runtime.tsv")));
    }
}
