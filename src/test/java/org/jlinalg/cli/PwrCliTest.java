/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/** Reference values from R 4.6.1 and pwr 1.3-0. */
final class PwrCliTest {
    private static final double INVERSE_TOLERANCE = 0.00014;
    @TempDir Path dir;
    private int attempt;

    private List<CSVRecord> run(int expected, String data) throws IOException {
        String name = "run" + ++attempt;
        Path input = dir.resolve(name + ".tsv"), out = dir.resolve(name);
        if (data != null) Files.writeString(input, data);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            int actual = PwrCli.run(new String[]{"--input", input.toString(), "--out", out.toString()},
                    stream, stream);
            assertEquals(expected, actual, log.toString(UTF_8));
        }
        assertFalse(Files.exists(out.resolve("work")));
        Path result = out.resolve("power.tsv");
        if (expected != 0) {
            assertTrue(log.toString(UTF_8).contains(expected == 3 ? "SKIP3" : "FAIL2"), log.toString(UTF_8));
            assertFalse(Files.exists(result));
            return List.of();
        }
        try (var reader = Files.newBufferedReader(result);
             var parser = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(reader)) {
            return parser.getRecords();
        }
    }

    private CSVRecord solve(String test, String header, String values, String solved) throws IOException {
        var rows = run(0, "id\ttest\t" + header + "\nref\t" + test + "\t" + values + "\n");
        assertEquals(1, rows.size());
        var row = rows.get(0);
        assertEquals("ref", row.get("id"));
        assertEquals(test, row.get("test"));
        assertEquals(solved, row.get("solved"));
        return row;
    }

    private static void check(CSVRecord row, String field, double expected, double tolerance) {
        assertEquals(expected, Double.parseDouble(row.get(field)), tolerance, row.get("test") + " " + field);
    }

    private void forward(String test, String header, String values, double expected) throws IOException {
        var row = solve(test, header, values, "power");
        for (String key : List.of("value", "power", "recomputed_power")) check(row, key, expected, 1e-7);
    }

    @Test void proportionAndNormalTestsRespectDirectionAndAllocation() throws IOException {
        forward("p", "n\th\talternative", "60\t-.3\tless", .751410913503404);
        forward("2p", "n\th", "48\t.4", .499895873715410);
        forward("2p2n", "n1\tn2\th\talternative\tsig.level", "37\t82\t.6\tgreater\t.01", .759051257775178);
        forward("norm", "n\td", "30\t-.25", .277810303567530);
    }

    @Test void tAndCorrelationTestsUsePwrConventions() throws IOException {
        forward("t", "n\td", "30\t.45", .402967571773916);
        forward("t", "n\td\ttype", "30\t.45\tpaired", .663698144848028);
        forward("t", "n\td\ttype\talternative", "30\t-.45\tone.sample\tless", .776891936422940);
        forward("t2n", "n1\tn2\td", "25\t40\t.5", .488588181051424);
        forward("r", "n\tr\talternative", "50\t-.28\tless", .636069824879967);
        forward("r", "n\tr", "33\t.3", .404114321901032);
    }

    @Test void noncentralFAndChiSquareTests() throws IOException {
        forward("anova", "k\tn\tf", "4\t15\t.25", .316580241336145);
        forward("f2", "u\tv\tf2", "3\t80\t.12", .741959229551089);
        forward("chisq", "N\tdf\tw", "135\t4\t.33", .884212611309822);
    }

    private void sample(String test, String header, String values, String solved, double value,
                        double target, double roundedPower) throws IOException {
        var row = solve(test, header, values, solved);
        check(row, "value", value, INVERSE_TOLERANCE);
        check(row, "power", target, 1e-12);
        check(row, "recomputed_power", target, 1e-6);
        check(row, "ceiling", Math.ceil(value), 0);
        check(row, "ceiling_power", roundedPower, 1e-7);
    }

    @Test void fractionalSampleSizesAndRoundedPowerAreSeparate() throws IOException {
        sample("2p", "h\tpower", ".31\t.8", "n", 163.34777807049, .8, .801560614556015);
        sample("2p2n", "h\tn1\tpower", ".55\t120\t.8", "n2", 33.10458846227, .8, .808120312344107);
        sample("t", "d\tpower\ttype", ".4\t.85\tpaired", "n", 58.06708442238, .85, .855710556657688);
        sample("t2n", "d\tn2\tpower", ".42\t124\t.8", "n1", 70.49220393954, .8, .801799809139496);
        sample("chisq", "df\tw\tpower", "4\t.3\t.9", "N", 171.16724802984, .9, .901565997211003);
        sample("anova", "k\tf\tpower", "3\t.25\t.8", "n", 52.39660160559, .8, .804887285363470);
    }

    @Test void signedEffectsAndRegressionDegreesOfFreedom() throws IOException {
        check(solve("norm", "n\tpower\talternative", "50\t.9\tless", "d"),
                "value", -.41385772589527, INVERSE_TOLERANCE);
        check(solve("r", "n\tpower\talternative", "50\t.8\tless", "r"),
                "value", -.34436710072253, INVERSE_TOLERANCE);
        check(solve("f2", "u\tf2\tpower", "4\t.15\t.9", "v"),
                "value", 102.562408921626, INVERSE_TOLERANCE);
    }

    @Test void blankAlphaUsesDefaultAndExplicitNaSolvesAlpha() throws IOException {
        var rows = run(0, "id\ttest\tn\th\tsig.level\tpower\n"
                + "default\t2p\t48\t.4\t\t\ninverse\tp\t60\t.3\tNA\t.6\n");
        assertEquals(2, rows.size());
        assertEquals("default", rows.get(0).get("id"));
        assertEquals("power", rows.get(0).get("solved"));
        check(rows.get(0), "value", .499895873715410, 1e-7);
        var inverse = rows.get(1);
        assertEquals("inverse", inverse.get("id"));
        assertEquals("sig.level", inverse.get("solved"));
        check(inverse, "value", .03841386028763, INVERSE_TOLERANCE);
        check(inverse, "power", .6, 1e-12);
        check(inverse, "recomputed_power", .600017834180497, INVERSE_TOLERANCE);
    }

    @Test void effectsHandleSignedProportionsVectorsAndRectangularTables() throws IOException {
        check(solve("ES.h", "p1\tp2", ".15\t.42", "effect.size"), "value", -.614706843658842, 1e-12);
        check(solve("ES.w1", "P0\tP1", ".25,.25,.25,.25\t.1,.2,.3,.4", "effect.size"),
                "value", .447213595499958, 1e-12);
        check(solve("ES.w2", "P", ".1,.2,.05;.15,.4,.1", "effect.size"),
                "value", .0605227532668803, 1e-12);
        check(solve("cohen.ES", "test.family\tsize", "anov\tmedium", "effect.size"), "value", .25, 1e-12);
    }

    @Test void malformedOrUnderdeterminedDesignsNeverPublishPartialTables() throws IOException {
        run(2, "id\ttest\tn\th\nvalid\tp\t60\t.3\nmissing\tp\t60\t\n");
        run(2, "id\ttest\tn\td\tsig.level\tpower\nextra\tt\t40\t.4\t.05\t.8\n");
        run(2, "id\ttest\tn\td\tsig.level\ninvalid\tnorm\t30\t.4\t1.1\n");
        run(2, "id\ttest\tP\nragged\tES.w2\t.1,.2;.7\n");
    }

    @Test void unavailableDesignFileIsSkipped() throws IOException {
        run(3, null);
    }
}
