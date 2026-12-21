/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class GwamaSexTest {
    @TempDir Path temp;
    private static final String AXES = "trait\tmarker\tcohort\tsex\tea\tnea\t";
    private static final String BETA = AXES + "beta\tse\n";
    private static final String OR = AXES + "or\tlower95\n";

    private Path run(int expected, String input, String scale, String... options) throws IOException {
        Path root = Files.createTempDirectory(temp, "case-");
        Path data = root.resolve("input.tsv"), out = root.resolve("fit");
        if (input != null) Files.writeString(data, input);
        var args = new ArrayList<>(List.of("--input", data.toString(), "--scale", scale, "--out", out.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(expected, GwamaSex.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        if (expected != 0) {
            assertTrue(log.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"), log::toString);
            assertFalse(Files.exists(out.resolve("results.tsv")));
        }
        return out;
    }

    private List<CSVRecord> fit(String input, String scale, String... options) throws IOException {
        Path dir = run(0, input, scale, options);
        try (var table = PhmTables.open(dir.resolve("results.tsv"))) {
            return table.getRecords();
        }
    }

    private static double value(CSVRecord row, String field) {
        return Double.parseDouble(row.get(field));
    }

    private static String pair(String trait, double male, double female) {
        return trait + "\trs1\ta\tM\tA\tC\t" + male + "\t1\n"
             + trait + "\trs1\ta\tF\tA\tC\t" + female + "\t1\n";
    }

    @Test void weightsAllStudiesAndReversesOnlyTheSwappedContribution() throws Exception {
        var rows = fit(BETA + "knee\trs1\ta\tM\tA\tC\t1\t1\n"
                + "knee\trs1\tb\tM\tC\tA\t-3\t0.5\n"
                + "knee\trs1\ta\tF\tA\tC\t-1\t1\n", "beta");
        assertEquals(1, rows.size());
        var row = rows.get(0);
        assertEquals("A", row.get("ea"));
        assertEquals("C", row.get("nea"));
        assertEquals(13.0 / 5, value(row, "male_beta"), 1e-12);
        assertEquals(1 / Math.sqrt(5), value(row, "male_se"), 1e-12);
        assertEquals(-1, value(row, "female_z"), 1e-12);
        assertEquals(2, value(row, "beta"), 1e-12);
        assertEquals(1 / Math.sqrt(6), value(row, "se"), 1e-12);
        assertEquals(2 * Math.sqrt(6), value(row, "z"), 1e-12);
        // Sum of the two squared stratum z scores is 34.8. The combined square is 24.
        assertEquals(Math.exp(-17.4), value(row, "p_diff"), 1e-18);
        assertEquals(10.8, value(row, "q_between"), 1e-12);
        assertEquals(0.0010203524222824772, value(row, "p_het"), 1e-14);
        assertEquals(0.31729732388715065, value(row, "female_p"), 1e-14);
        assertEquals(9.806126969640767e-7, value(row, "p"), 1e-16);
        assertEquals("NONE", row.get("screen"));
    }

    @Test void logOddsUsesTheSuppliedLowerLimitBeforeSwapping() throws Exception {
        var row = fit(OR + "hip\trs2\tb\tF\tC\tA\t1.5\t1.2\n"
                + "hip\trs2\ta\tM\tA\tC\t2\t1.6\n", "or").get(0);
        double se = Math.log(1.25) / 1.96;
        assertEquals("C", row.get("ea"));
        assertEquals(Math.log(1.5), value(row, "female_beta"), 1e-12);
        assertEquals(-Math.log(2), value(row, "male_beta"), 1e-12);
        assertEquals(se, value(row, "male_se"), 1e-12);
        assertEquals(se, value(row, "female_se"), 1e-12);
        assertEquals(Math.log(.75) / 2, value(row, "beta"), 1e-12);
    }

    @Test void r035RequiresAllThreeTestsAndAnExplicitNominalRuleForOppositeSigns() throws Exception {
        String input = BETA + pair("aboveHet", 8, 4.48) + pair("belowHet", 8, 4.46)
                + pair("weakDiff", 5.7, .1) + pair("weakSingle", 5.68, -2.5)
                + pair("opposite", -2, 8) + pair("weakOther", 8, -1);
        var rows = fit(input, "beta", "--profile", "r035");
        assertEquals(List.of("aboveHet", "belowHet", "weakDiff", "weakSingle", "opposite", "weakOther"),
                rows.stream().map(r -> r.get("trait")).toList());
        assertEquals(List.of("FAIL", "PASS", "FAIL", "FAIL", "REVIEW_NOMINAL", "REVIEW_NOMINAL"),
                rows.stream().map(r -> r.get("screen")).toList());
        assertTrue(value(rows.get(0), "p_het") > .0125);
        assertTrue(value(rows.get(1), "p_het") < .0125);
        assertTrue(value(rows.get(2), "male_p") < 1.3e-8 && value(rows.get(2), "p_diff") > 1.3e-8);
        assertTrue(value(rows.get(3), "male_p") > 1.3e-8 && value(rows.get(3), "p_diff") < 1.3e-8);
        var explicit = fit(input, "beta", "--profile", "r035", "--nominal-p", "0.05");
        assertEquals("PASS", explicit.get(4).get("screen"));
        assertEquals("FAIL", explicit.get(5).get("screen"));
    }

    @Test void p074UsesTheOneDegreeChiSquareEvenWhenTheLegacyTailCrossesTheCutoff() throws Exception {
        var rows = fit(BETA + pair("under", 2.576 * Math.sqrt(2), 0)
                + pair("over", 2.575 * Math.sqrt(2), 0), "beta", "--profile", "p074");
        assertTrue(value(rows.get(0), "p_het") > .01);
        assertTrue(value(rows.get(0), "p_between") < .01);
        assertTrue(value(rows.get(1), "p_between") > .01);
        assertEquals("PASS", rows.get(0).get("screen"));
        assertEquals("FAIL", rows.get(1).get("screen"));
    }

    @Test void aSingleStratumCannotSupplyAnyBetweenSexEvidence() throws Exception {
        var rows = fit(BETA + "hip\trs1\ta\tF\tA\tC\t3\t0.5\n"
                + "knee\trs1\ta\tM\tA\tC\t4\t0.5\n", "beta", "--profile", "r035");
        assertEquals(2, rows.size());
        assertEquals(6, value(rows.get(0), "female_z"), 1e-12);
        assertEquals(8, value(rows.get(1), "male_z"), 1e-12);
        assertEquals("NA", rows.get(0).get("male_p"));
        assertEquals("NA", rows.get(1).get("female_p"));
        for (var row : rows) {
            for (String key : List.of("p_diff", "p_het", "q_between", "p_between"))
                assertEquals("NA", row.get(key), key);
            assertEquals("INCOMPLETE", row.get("screen"));
        }
    }

    @Test void lateDuplicatesMismatchesAndBadMeasurementsRejectTheEntireFit() throws Exception {
        String start = BETA + pair("first", 1, 2) + "last\trs2\ta\tM\tA\tC\t1\t1\n";
        for (String fields : List.of("M\tA\tC\t2\t1", "F\tT\tG\t1\t1", "X\tA\tC\t1\t1",
                "F\tA\tC\tNaN\t1", "F\tA\tC\t1\t0", "F\tA\tC\t1\t-1"))
            run(2, start + "last\trs2\ta\t" + fields + "\n", "beta");
        for (String values : List.of("1\t1", "1\t1.2", "0\t0", "1\t-2"))
            run(2, OR + "hip\trs1\ta\tM\tC\tA\t" + values + "\n", "or");
    }

    @Test void missingSummaryFileIsAnActionableSkip() throws Exception {
        Path out = run(3, null, "beta");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
    }

    @Test void reportedScoresKeepObservedAxisAndNeverInventEffects() throws Exception {
        String data = "trait\tmarker\tea\tnea\tz\tmale_z\tfemale_z\n"
                + "trait\tlead A\tT\tTA\t4\t2\t6\n";
        var row = fit(data, "z", "--profile", "r035").get(0);
        assertEquals("lead A", row.get("marker"));
        assertEquals("NA", row.get("beta"));
        assertEquals("NA", row.get("female_se"));
        assertEquals("NA", row.get("p_between"));
        assertEquals(Math.exp(-20), value(row, "p_diff"), 1e-20);
        assertEquals("PASS", row.get("screen"));
        run(2, data, "z", "--profile", "p074");
        run(2, data, "z", "--ldsc", "true");
        run(2, data, "z", "--nominal-p", ".05");
        run(2, data + "trait\tlead A\tT\tTA\t4\t2\t6\n", "z");
    }

    @Test void explicitSingleAlleleAndInterceptPoliciesAndNoncontiguousRows() throws Exception {
        String data = AXES + "beta\tse\tldsc_intercept\n"
                + "a\tr1\tc\tM\tT\t.\t1\t.5\t4\n"
                + "a\tr1\tc\tF\tT\t.\t1\t1\t.95\n";
        run(2, data, "beta");
        var row = fit(data, "beta", "--ldsc", "true", "--effect-only", "true").get(0);
        assertEquals(1, value(row, "male_se"));
        assertEquals(1, value(row, "female_se"));
        // The legacy tail takes the absolute difference of rounded squared Z scores.
        assertEquals(1, value(row, "p_het"), 5e-7); // GWAMA prints 1.000000.
        assertEquals(1, value(row, "p_between"));
        run(2, data.replace("F\tT", "F\tA"), "beta", "--effect-only", "true");
        run(2, BETA + pair("A", 2, 3) + pair("B", 1, 4) + pair("A", 1, 2), "beta");
    }
}
