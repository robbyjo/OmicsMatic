/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class LdscLeadsTest {
    @TempDir Path temp;

    private static final String HEADER = "study\ttrait\tn_independent_leads\th2_obs\th2_obs_se\tgroup\textra\n";
    private static final String ROWS = "S&A\tt1\t0\t-.25\t.2\tA<B\tfirst\n"
            + "S&A\tt2\t1.0\t.75\t0\tA<B\tsecond\n"
            + "S&A\tt3\t2\t.25\t.1\tC&D\tthird\n"
            + "S&A\tt4\t3\t1.25\t.3\tC&D\tfourth\n";
    private static final String TABLE = HEADER + ROWS;

    private Path input(String text) throws IOException {
        return Files.writeString(Files.createTempFile(temp, "traits-", ".tsv"), text);
    }

    private Path execute(Path file, int code, String... options) throws Exception {
        Path out = temp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of("h2-leads", "--input", file.toString(), "--out", out.toString()));
        args.addAll(List.of(options));
        var errors = new ByteArrayOutputStream();
        try (var stdout = new PrintStream(OutputStream.nullOutputStream());
             var stderr = new PrintStream(errors, true, UTF_8)) {
            int rc = LdscToolsCli.run(args.toArray(String[]::new), stdout, stderr);
            assertEquals(code, rc, errors.toString(UTF_8));
        }
        String log = errors.toString(UTF_8);
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        for (String text : List.of(log, warnings)) {
            if (code == 0) {
                assertTrue(text.contains("correlated"), text);
                assertTrue(text.contains("95%"), text);
            } else assertTrue(text.contains(code == 3 ? "SKIP3" : "FAIL2"), text);
        }
        if (code != 0) {
            for (String name : List.of("points.tsv", "summary.tsv", "curve.tsv", "groups.tsv", "plot.svg"))
                assertFalse(Files.exists(out.resolve(name)), name);
        }
        return out;
    }

    private List<Map<String,String>> rows(Path out, String name, String columns) throws IOException {
        try (var table = PhmTables.open(out.resolve(name))) {
            assertEquals(List.of(columns.split(" ")), table.getHeaderNames(), name);
            return table.getRecords().stream().map(r -> r.toMap()).toList();
        }
    }

    private static void check(Map<String,String> row, String key, double expected) {
        assertEquals(expected, Double.parseDouble(row.get(key)), 1e-10, key);
    }

    @Test void unweightedFitIncludesZeroCountsZeroSeAndUnclippedEstimates() throws Exception {
        Path out = execute(input(TABLE), 0, "--bars", "se");
        var summary = rows(out, "summary.tsv", "study traits groups intercept slope pearson_r r_squared "
                + "residual_se slope_se intercept_se bars");
        assertEquals(1, summary.size());
        var s = summary.get(0);
        assertEquals("S&A", s.get("study"));
        assertEquals("se", s.get("bars"));
        check(s, "traits", 4);
        check(s, "groups", 2);
        // xbar=1.5, ybar=.5, Sxx=5, Sxy=2, Syy=1.25, RSS=.45, residual df=2.
        check(s, "intercept", -.1);
        check(s, "slope", .4);
        check(s, "pearson_r", .8);
        check(s, "r_squared", .64);
        check(s, "residual_se", Math.sqrt(.225));
        check(s, "slope_se", Math.sqrt(.045));
        check(s, "intercept_se", Math.sqrt(.1575));
        var points = rows(out, "points.tsv", "study trait group n_independent_leads h2_obs h2_obs_se "
                + "lower_se upper_se lower_95 upper_95 fitted residual");
        assertEquals(4, points.size());
        double[] y = {-.25, .75, .25, 1.25}, se = {.2, 0, .1, .3}, fitted = {-.1, .3, .7, 1.1};
        for (int i = 0; i < 4; i++) {
            var p = points.get(i);
            assertEquals("S&A", p.get("study"));
            assertEquals("t" + (i + 1), p.get("trait"));
            assertEquals(i < 2 ? "A<B" : "C&D", p.get("group"));
            check(p, "n_independent_leads", i);
            check(p, "h2_obs", y[i]);
            check(p, "h2_obs_se", se[i]);
            check(p, "lower_se", y[i] - se[i]);
            check(p, "upper_se", y[i] + se[i]);
            check(p, "lower_95", y[i] - 1.959963984540054 * se[i]);
            check(p, "upper_95", y[i] + 1.959963984540054 * se[i]);
            check(p, "fitted", fitted[i]);
            check(p, "residual", y[i] - fitted[i]);
        }
        var groups = rows(out, "groups.tsv", "group traits mean_h2");
        assertEquals(2, groups.size());
        Map<String,Double> means = Map.of("A<B", .25, "C&D", .75);
        assertEquals(means.keySet(), Set.of(groups.get(0).get("group"), groups.get(1).get("group")));
        for (var g : groups) {
            check(g, "traits", 2);
            check(g, "mean_h2", means.get(g.get("group")));
        }
    }

    @Test void meanConfidenceBandUsesStudentQuantileAtAllEightyGridPoints() throws Exception {
        Path out = execute(input(TABLE), 0, "--bars", "ci95");
        var curve = rows(out, "curve.tsv", "n_independent_leads fitted lower_95 upper_95");
        assertEquals(80, curve.size());
        // For df=2, F(t)=.5 + t/(2*sqrt(t*t+2)). Invert at .975 independently.
        double t = .95 * Math.sqrt(2 / (1 - .95 * .95));
        for (int i = 0; i < curve.size(); i++) {
            double x = 3.0 * i / 79, mean = -.1 + .4 * x;
            double width = t * Math.sqrt(.225 * (.25 + (x - 1.5) * (x - 1.5) / 5));
            var point = curve.get(i);
            check(point, "n_independent_leads", x);
            check(point, "fitted", mean);
            check(point, "lower_95", mean - width);
            check(point, "upper_95", mean + width);
        }
    }

    @Test void compressedInputAndBothBarModesPreserveFitAndProduceEscapedSvg() throws Exception {
        Path compressed = temp.resolve("table.tsv.gz");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(compressed))) {
            gzip.write(TABLE.getBytes(UTF_8));
        }
        var a = execute(input(TABLE), 0, "--bars", "se");
        var b = execute(compressed, 0, "--bars", "ci95");
        for (String file : List.of("points.tsv", "curve.tsv", "groups.tsv"))
            assertEquals(-1, Files.mismatch(a.resolve(file), b.resolve(file)), file);
        assertEquals("ci95", rows(b, "summary.tsv", "study traits groups intercept slope pearson_r r_squared "
                + "residual_se slope_se intercept_se bars").get(0).get("bars"));
        assertNotEquals(-1, Files.mismatch(a.resolve("plot.svg"), b.resolve("plot.svg")));
        for (Path out : List.of(a, b)) {
            var factory = DocumentBuilderFactory.newInstance();
            factory.setFeature("http://apache.org/xml/features/disallow-doctype-decl", true);
            var svg = factory.newDocumentBuilder().parse(out.resolve("plot.svg").toFile()).getDocumentElement();
            assertEquals("svg", svg.getNodeName());
            assertTrue(svg.getTextContent().contains("A<B"));
            assertTrue(svg.getTextContent().contains("C&D"));
        }
    }

    @Test void minimumThreeTraitsAllowRepeatedCountsAndNegativeSlope() throws Exception {
        var out = execute(input(HEADER + "s\ta\t1\t2\t.2\tg\tx\ns\tb\t1\t1\t.1\tg\ty\n"
                + "s\tc\t2\t0\t0\tg\tz\n"), 0, "--bars", "se");
        var fit = rows(out, "summary.tsv", "study traits groups intercept slope pearson_r r_squared "
                + "residual_se slope_se intercept_se bars").get(0);
        check(fit, "slope", -1.5);
        check(fit, "pearson_r", -Math.sqrt(.75));
    }

    @Test void rejectsMissingColumnsAndInvalidIdentityFields() throws Exception {
        execute(input(TABLE.replace("h2_obs_se", "other")), 2, "--bars", "se");
        execute(input(TABLE.replace("S&A\tt2", "s\tt2")), 2, "--bars", "se");
        execute(input(TABLE.replace("t3", "t1")), 2, "--bars", "se");
        for (String key : List.of("S&A", "t2", "A<B"))
            for (String invalid : List.of("", "NA", " " + key, key + " ", "\"" + key + " \""))
                execute(input(TABLE.replace(key, invalid)), 2, "--bars", "se");
    }

    @Test void rejectsInvalidCountsNonfiniteEstimatesAndInvalidUncertainties() throws Exception {
        for (String count : List.of("NA", "-1", "0.75", "Infinity"))
            execute(input(TABLE.replace("1.0", count)), 2, "--bars", "se");
        for (String h2 : List.of("NA", "NaN", "-Infinity"))
            execute(input(TABLE.replace("-.25", h2)), 2, "--bars", "se");
        for (String se : List.of("NA", "-.1", "Infinity", "NaN"))
            execute(input(TABLE.replace("\t.2\t", "\t" + se + "\t")), 2, "--bars", "se");
    }

    @Test void rejectsTooFewTraitsAndConstantCoordinates() throws Exception {
        execute(input(TABLE.substring(0, TABLE.indexOf("S&A\tt3"))), 2, "--bars", "se");
        execute(input(HEADER + "s\ta\t0\t0\t0\tg\tx\ns\tb\t0\t2\t0\tg\ty\n"
                + "s\tc\t0\t3\t0\tg\tz\n"), 2, "--bars", "se");
        execute(input(HEADER + "s\ta\t1\t1\t0\tg\tx\ns\tb\t2\t1\t0\tg\ty\n"
                + "s\tc\t3\t1\t0\tg\tz\n"), 2, "--bars", "se");
    }

    @Test void requiresExplicitBarsAndSkipsMissingFile() throws Exception {
        Path t = input(TABLE);
        execute(t, 2);
        execute(t, 2, "--bars", "prediction");
        execute(temp.resolve("absent.tsv"), 3, "--bars", "ci95");
    }
}
