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

/** R 4.6.1, MASS 7.3-65, polr(ordered(stage, c("low","mid","high")) ~ prs + age + sex,
 * Hess=TRUE, method="logistic", control=list(reltol=1e-12, maxit=2000)). */
final class StudyOrderedTest {
    private static final String LEVELS = "low,mid,high";
    private static final String INPUT = data();
    @TempDir Path dir;
    private int attempt;

    // Ten observations per cell. Age denotes a centered and scaled covariate.
    private static String data() {
        int[] low = {6,5,5,4,4,3,3,2,2,1,2,1};
        int[] mid = {2,3,2,3,3,3,3,4,4,3,2,2};
        var t = new StringBuilder("id\tstage\tprs\tage\tsex\tunused\n");
        for (int i = 0; i < low.length; i++) {
            for (int j = 0; j < 10; j++) {
                String stage = j < low[i] ? "low" : j < low[i] + mid[i] ? "mid" : "high";
                t.append("s").append(10 * i + j + 1).append('\t').append(stage).append('\t')
                        .append(i / 4 - 1).append('\t').append(i % 4 < 2 ? -1 : 1).append('\t')
                        .append(i % 2 == 0 ? "F" : "M").append("\tNA\n");
            }
        }
        return t.toString();
    }

    private Path run(int expected, String data, String levels, String score, String... extra) throws IOException {
        String key = "fit" + ++attempt;
        Path input = dir.resolve(key + ".tsv"), out = dir.resolve(key);
        if (data != null) Files.writeString(input, data);
        var args = new ArrayList<>(List.of("polr", "--input", input.toString(), "--out", out.toString(),
                "--response", "stage", "--terms", "prs,age,sex", "--factors", "sex"));
        if (levels != null) Collections.addAll(args, "--levels", levels);
        if (score != null) Collections.addAll(args, "--score", score);
        Collections.addAll(args, extra);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            int actual = StudyRegressionCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, actual, log.toString(UTF_8));
        }
        if (expected != 0) {
            assertTrue(log.toString(UTF_8).contains(expected == 3 ? "SKIP3" : "FAIL2"), log.toString(UTF_8));
            for (String file : List.of("coefficients", "thresholds", "estimates", "fit", "observed"))
                assertFalse(Files.exists(out.resolve(file + ".tsv")), file);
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

    private static CSVRecord one(List<CSVRecord> rows, String key, String value) {
        var hits = rows.stream().filter(r -> value.equals(r.get(key))).toList();
        assertEquals(1, hits.size(), key + "=" + value);
        return hits.get(0);
    }

    private static void check(CSVRecord r, String field, double expected) {
        assertEquals(expected, Double.parseDouble(r.get(field)), 3e-6 * Math.abs(expected) + 2e-8, field);
    }

    @Test void matchesMassSlopesWaldOddsRatiosAndThresholds() throws IOException {
        Path out = run(0, INPUT, LEVELS, "prs", "--id", "id", "--references", "sex=F");
        var design = read(out, "design");
        assertEquals(List.of("prs", "age", "sexM"), design.stream().map(r -> r.get("term")).toList());
        assertEquals("F", one(design, "term", "sexM").get("reference"));
        var slopes = read(out, "coefficients");
        assertEquals(3, slopes.size());
        var prs = one(slopes, "term", "prs");
        check(prs, "estimate", .79936929466644);
        check(prs, "se", .22172742927676);
        check(prs, "z", 3.60518902543476);
        check(prs, "p", .000311925805264109);
        check(prs, "odds_ratio", 2.22413771051386);
        check(prs, "lower", 1.44021371950662);
        check(prs, "upper", 3.43476005562874);
        check(one(slopes, "term", "age"), "estimate", .208700316470798);
        check(one(slopes, "term", "sexM"), "estimate", .406159083430218);
        var cuts = read(out, "thresholds");
        assertEquals(2, cuts.size());
        check(one(cuts, "threshold", "low|mid"), "estimate", -.640195278499538);
        check(one(cuts, "threshold", "low|mid"), "se", .266641669342089);
        check(one(cuts, "threshold", "mid|high"), "estimate", .671880013585170);
        check(one(cuts, "threshold", "mid|high"), "se", .267282989225296);
        var fit = read(out, "fit");
        assertEquals(1, fit.size());
        assertEquals("120", fit.get(0).get("rows"));
        assertEquals("5", fit.get(0).get("parameters"));
        assertEquals(-122.5163700543738, Double.parseDouble(fit.get(0).get("log_likelihood")), 1e-7);
        assertEquals(255.0327401087476, Double.parseDouble(fit.get(0).get("aic")), 2e-7);
    }

    @Test void probabilitiesFollowDeclaredOrderAndSumToOneForEachParticipant() throws IOException {
        Path out = run(0, INPUT, LEVELS, "prs", "--id", "id");
        var rows = read(out, "estimates");
        assertEquals(360, rows.size());
        var labels = List.of("low", "mid", "high");
        for (int i = 0; i < 120; i++) {
            double total = 0;
            for (int j = 0; j < 3; j++) {
                var r = rows.get(i * 3 + j);
                assertEquals("s" + (i + 1), r.get("id"));
                assertEquals(labels.get(j), r.get("category"));
                double p = Double.parseDouble(r.get("probability"));
                assertTrue(p >= 0 && p <= 1);
                total += p;
            }
            assertEquals(1, total, 1e-12);
        }
        assertEquals("low", rows.get(0).get("observed"));
        check(rows.get(0), "probability", .590945242574436);
        check(rows.get(1), "probability", .251952617907819);
        check(rows.get(2), "probability", .157102139517745);
        check(rows.get(3 * 102 + 2), "probability", .583264634719742);
        var counts = read(out, "observed");
        assertEquals(labels, counts.stream().map(r -> r.get("category")).toList());
        assertEquals(List.of("38", "34", "48"), counts.stream().map(r -> r.get("count")).toList());
        check(counts.get(0), "proportion", 38.0 / 120);
    }

    @Test void changingOrderOrReferenceChangesTheCorrectContrasts() throws IOException {
        Path reversed = run(0, INPUT, "high,mid,low", "prs");
        var effect = one(read(reversed, "coefficients"), "term", "prs");
        check(effect, "estimate", -.79936929466644);
        check(effect, "odds_ratio", 1 / 2.22413771051386);
        check(effect, "lower", 1 / 3.43476005562874);
        check(one(read(reversed, "thresholds"), "threshold", "high|mid"), "estimate", -.671880013585170);
        check(read(reversed, "estimates").get(0), "probability", .157102139517745);

        Path male = run(0, INPUT, LEVELS, "prs", "--references", "sex=M");
        var slopes = read(male, "coefficients");
        check(one(slopes, "term", "sexF"), "estimate", -.406159083430218);
        check(one(slopes, "term", "prs"), "estimate", .79936929466644);
        check(read(male, "estimates").get(0), "probability", .590945242574436);
    }

    @Test void exclusionsUseOnlySelectedFieldsAndRetainOriginalRowNumbers() throws IOException {
        String extra = "omit1\tNA\t0\t1\tM\tNA\nomit2\thigh\tNaN\t\tF\tNA\n";
        String data = INPUT.replace("s1\tlow", extra + "s1\tlow");
        Path out = run(0, data, LEVELS, "prs", "--id", "id");
        var excluded = read(out, "excluded");
        assertEquals(2, excluded.size());
        assertEquals("stage", one(excluded, "id", "omit1").get("missing_fields"));
        assertEquals("prs,age", one(excluded, "id", "omit2").get("missing_fields"));
        var first = read(out, "estimates").get(0);
        assertEquals("s1", first.get("id"));
        assertEquals("3", first.get("row"));
        check(first, "probability", .590945242574436);
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("completed-with-warnings"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("excluded.tsv"));
    }

    @Test void rejectsAmbiguousUnrepresentedAndUnrecognizedStages() throws IOException {
        run(2, INPUT, null, "prs");
        for (String bad : List.of("low,high", "low,,high", "low,mid,mid", "low,mid,high,absent", "low,mid|high,high"))
            run(2, INPUT, bad, "prs");
        run(2, INPUT.replace("s1\tlow", "s1\tother"), LEVELS, "prs");
    }

    @Test void rejectsInvalidPredictorsAndIncorrectModelOptions() throws IOException {
        run(2, INPUT, LEVELS, null);
        run(2, INPUT, LEVELS, "unused");
        run(2, INPUT, LEVELS, "sex");
        run(2, INPUT, LEVELS, "prs", "--references", "sex=unknown");
        run(2, INPUT, LEVELS, "prs", "--grid", "-1,0,1");
        run(2, INPUT, LEVELS, "prs", "--baseline", "low");
        String constantAge = INPUT.replace("\t1\tF\tNA", "\t-1\tF\tNA").replace("\t1\tM\tNA", "\t-1\tM\tNA");
        run(2, constantAge, LEVELS, "prs");
    }

    @Test void distinguishesMissingInputFromInvalidIds() throws IOException {
        run(3, null, LEVELS, "prs");
        run(2, INPUT.replace("s2\tlow", "s1\tlow"), LEVELS, "prs", "--id", "id");
        run(2, INPUT, LEVELS, "prs", "--id", "stage");
    }
}
