/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class NlmeCliTest {
    @TempDir Path dir;
    private int attempt;
    private static final String DESIGN = "subject\ttime\tresponse\tintercept\tko\tday\tko_day\n";
    private static final String FIGURE = "subject\ttime\tvolume\tgroup\n";

    private Path run(int exit, String data, String... flags) throws Exception {
        String name = "trial" + ++attempt;
        Path input = dir.resolve(name + ".tsv"), out = dir.resolve(name);
        if (data != null) Files.writeString(input, data);
        var args = new ArrayList<>(List.of("--input", input.toString(), "--out", out.toString()));
        Collections.addAll(args, flags);
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int actual = NlmeCli.run(args.toArray(String[]::new), stream, stream);
            String message = bytes.toString(UTF_8);
            assertEquals(exit, actual, message);
            if (exit != 0) {
                String tag = exit == 3 ? "SKIP3" : "FAIL2";
                assertTrue(message.contains(tag), message);
                for (String table : List.of("fit", "fixed", "coefficients", "covariance", "random", "subjects",
                        "observations", "lrt"))
                    assertFalse(Files.exists(out.resolve(table + ".tsv")), table);
                if (Files.isRegularFile(out.resolve("WARNINGS.md")))
                    assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(tag));
            }
        }
        return out;
    }

    private static List<Map<String,String>> rows(Path out, String name) throws IOException {
        var result = new ArrayList<Map<String,String>>();
        var tsv = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get();
        try (var input = Files.newBufferedReader(out.resolve(name + ".tsv")); var parser = tsv.parse(input)) {
            for (var row : parser) {
                assertTrue(row.isConsistent());
                result.add(row.toMap());
            }
        }
        return result;
    }

    private static Map<String,String> one(Path out, String table, String... keys) throws IOException {
        var selected = rows(out, table);
        for (int i = 0; i < keys.length; i += 2) {
            String key = keys[i], wanted = keys[i + 1];
            selected.removeIf(r -> !wanted.equals(r.get(key)));
        }
        assertEquals(1, selected.size(), table + " " + Arrays.toString(keys));
        return selected.get(0);
    }

    private static double value(Map<String,String> row, String name) {
        double x = Double.parseDouble(row.get(name));
        assertTrue(Double.isFinite(x), row.toString());
        return x;
    }

    // R 4.6.1, nlme 3.1-169. lme(y ~ ko + day + ko_day, random = ~1 | subject),
    // ~0 + day | subject, or ~day | subject. Explicit design intercept is a column of ones.
    private static String data(boolean figure) {
        int[] a = {-21, 12, -15, 22, 5, 14, -18, 8, -9, 23};
        int[] s = {-4, 5, 1, -2, 4, 6, -4, 0, 5, -2};
        var text = new StringBuilder(figure ? FIGURE : DESIGN);
        for (int i = 1; i <= 10; i++) {
            int ko = i > 5 ? 1 : 0;
            for (int day = 0; day < 5; day++) {
                double y = 10 + .8 * day - .7 * ko + .55 * day * ko + a[i - 1] / 10.0
                        + s[i - 1] * day / 10.0 + ((11 * i + day * 7 + i * day * 3) % 13 - 6) / 20.0;
                text.append('s').append(i).append('\t').append(day).append('\t');
                if (figure) {
                    text.append(y * y * y).append('\t').append(ko == 0 ? "Cas-9 control" : "HNF4g KO");
                } else {
                    text.append(y).append("\t1\t").append(ko).append('\t').append(day).append('\t').append(ko * day);
                }
                text.append('\n');
            }
        }
        return text.toString();
    }

    @Test void defaultRemlInterceptMatchesNlmeLikelihoodAndInference() throws Exception {
        var out = run(0, data(false));
        var fit = one(out, "fit");
        assertEquals("REML", fit.get("method"));
        assertEquals(50, value(fit, "n"));
        assertEquals(10, value(fit, "subjects"));
        assertEquals(6, value(fit, "df"));
        assertEquals(-68.59504665317, value(fit, "logLik"), 1e-6);
        assertEquals(149.19009330634, value(fit, "AIC"), 2e-6);
        assertEquals(160.16194168528, value(fit, "BIC"), 2e-6);
        assertEquals(.65137506376, value(fit, "sigma"), 2e-5);
        assertEquals(4.44716210513, value(one(out, "random"), "covariance"), 2e-4);
        var ko = one(out, "fixed", "term", "ko");
        assertEquals(-.536, value(ko, "estimate"), 1e-7);
        assertEquals(8, value(ko, "df"));
        assertEquals(.70611359031, value(ko, "p_value"), 2e-5);
        var change = one(out, "fixed", "term", "ko_day");
        assertEquals(.618, value(change, "estimate"), 1e-7);
        assertEquals(.13027501275, value(change, "std_error"), 2e-5);
        assertEquals(38, value(change, "df"));
        assertEquals(4.74381070434, value(change, "statistic"), 2e-4);
        assertEquals(2.94576379531e-5, value(change, "p_value"), 2e-8);
        assertEquals(.848, value(one(out, "coefficients", "term", "day"), "estimate"), 1e-7);
        assertFalse(Files.exists(out.resolve("lrt.tsv")));
    }

    @Test void mlUsesUnadjustedCovarianceButAdjustedSummaryAndSlopeOnlyBlups() throws Exception {
        var out = run(0, data(false), "--random", "slope", "--method", "ml");
        var fit = one(out, "fit");
        assertEquals("ML", fit.get("method"));
        assertEquals(-84.79847711204, value(fit, "logLik"), 1e-6);
        assertEquals(193.06909225664, value(fit, "BIC"), 2e-6);
        assertEquals(1.00188156319, value(fit, "sigma"), 2e-5);
        var day = one(out, "fixed", "term", "day");
        double variance = value(one(out, "covariance", "row", "day", "column", "day"), "covariance");
        assertEquals(.11821897778, variance, 2e-5);
        assertEquals(.35846741677, value(day, "std_error"), 2e-5);
        assertEquals(Math.sqrt(variance * 50 / 46), value(day, "std_error"), 1e-9);
        assertEquals(.02320454433, value(day, "p_value"), 2e-5);
        assertEquals(.49071822222, value(one(out, "random"), "covariance"), 2e-5);
        assertEquals(-1.10655144296, value(one(out, "subjects", "subject", "s1", "term", "day"), "estimate"), 2e-5);
        var first = rows(out, "observations").get(0);
        assertEquals(10.162, value(first, "marginal"), 1e-7);
        assertEquals(value(first, "marginal"), value(first, "fitted"), 1e-10);
    }

    @Test void correlatedRandomInterceptAndSlopeRecoverOffDiagonalAndSubjectTrajectories() throws Exception {
        var out = run(0, data(false), "--random", "both", "--method", "reml");
        var fit = one(out, "fit");
        assertEquals(8, value(fit, "df"));
        assertEquals(-38.69017623336, value(fit, "logLik"), 1e-5);
        assertEquals(.21228913923, value(fit, "sigma"), 1e-4);
        assertEquals(2.88285865609, value(one(out, "random", "row", "intercept", "column", "intercept"),
                "covariance"), 5e-4);
        assertEquals(.22990576635, value(one(out, "random", "row", "day", "column", "intercept"),
                "covariance"), 2e-4);
        assertEquals(.18013073922, value(one(out, "random", "row", "day", "column", "day"),
                "covariance"), 2e-4);
        assertEquals(20, rows(out, "subjects").size());
        double a = value(one(out, "subjects", "subject", "s1", "term", "intercept"), "estimate");
        double b = value(one(out, "subjects", "subject", "s1", "term", "day"), "estimate");
        assertEquals(-2.14222758295, a, 2e-4);
        assertEquals(-.46519119322, b, 2e-4);
        var records = rows(out, "observations");
        assertEquals(50, records.size());
        for (var r : records) {
            if (r.get("subject").equals("s1"))
                assertEquals(value(r, "marginal") + a + b * value(r, "time"), value(r, "fitted"), 1e-9);
            assertEquals(value(r, "response") - value(r, "fitted"), value(r, "residual"), 1e-9);
        }
    }

    @Test void oneColumnDesignDoesNotAddAnIntercept() throws Exception {
        var text = new StringBuilder("subject\ttime\tresponse\tday\n");
        data(false).lines().skip(1).forEach(line -> {
            var fields = line.split("\t");
            text.append(fields[0]).append('\t').append(fields[1]).append('\t').append(fields[2])
                    .append('\t').append(fields[5]).append('\n');
        });
        var out = run(0, text.toString(), "--method", "ml");
        assertEquals(-93.2188028393, value(one(out, "fit"), "logLik"), 1e-6);
        var fixed = one(out, "fixed");
        assertEquals("day", fixed.get("term"));
        assertEquals(1.16953170627, value(fixed, "estimate"), 2e-5);
    }

    @Test void singletonsAndRepeatedTimesKeepIndependentRows() throws Exception {
        String text = data(false);
        // Keep only day zero for s10 and append a distinct second measurement at s1/day zero.
        text = text.substring(0, text.indexOf("s10\t1\t")) + "s1\t0\t8.50\t1\t0\t0\t0\n";
        var out = run(0, text);
        var fit = one(out, "fit");
        assertEquals(47, value(fit, "n"));
        assertEquals(10, value(fit, "subjects"));
        assertEquals(-66.82663099977, value(fit, "logLik"), 1e-6);
        assertEquals(.72276096436, value(one(out, "fixed", "term", "ko_day"), "estimate"), 2e-5);
        var records = rows(out, "observations");
        assertEquals(47, records.size());
        assertEquals(47, records.stream().map(x -> x.get("index")).distinct().count());
        assertEquals(1, records.stream().filter(x -> x.get("subject").equals("s10")).count());
        var repeated = records.stream().filter(x -> x.get("subject").equals("s1") && value(x, "time") == 0).toList();
        assertEquals(2, repeated.size());
        assertEquals(value(repeated.get(0), "fitted"), value(repeated.get(1), "fitted"), 1e-9);
        assertEquals(.35, Math.abs(value(repeated.get(0), "residual") - value(repeated.get(1), "residual")), 1e-9);
    }

    @Test void reducedComparisonRefitsBothModelsWithMlForDifferentFixedEffects() throws Exception {
        for (String method : List.of("reml", "ml")) {
            var out = run(0, data(false), "--method", method, "--reduced", "intercept,day");
            var lrt = one(out, "lrt");
            assertEquals(2, value(lrt, "df"));
            assertEquals(18.93705195077, value(lrt, "statistic"), 1e-5);
            assertEquals(7.72451849105e-5, value(lrt, "p_value"), 1e-8);
            var fits = rows(out, "fit");
            double logLik = method.equals("reml") ? -68.59504665317 : -67.26158464428;
            assertTrue(fits.stream().anyMatch(r -> method.equalsIgnoreCase(r.get("method"))
                    && Math.abs(value(r, "logLik") - logLik) < 1e-6));
        }
    }

    @Test void figureProfileTransformsVolumesAndUsesTheCorrectControlGroup() throws Exception {
        var out = run(0, data(true), "--profile", "fig2f");
        assertEquals(10.162, value(one(out, "fixed", "term", "intercept"), "estimate"), 1e-7);
        assertEquals(-.536, value(one(out, "fixed", "term", "ko"), "estimate"), 1e-7);
        assertEquals(.848, value(one(out, "fixed", "term", "day"), "estimate"), 1e-7);
        assertEquals(.618, value(one(out, "fixed", "term", "ko_day"), "estimate"), 1e-7);
        assertEquals(8.15, value(rows(out, "observations").get(0), "response"), 1e-9);
        assertEquals(-3.02036728876, value(one(out, "subjects", "subject", "s1", "term", "intercept"),
                "estimate"), 2e-5);
        assertEquals(18.93705195077, value(one(out, "lrt"), "statistic"), 1e-5);
    }

    @Test void profileRejectsBadGroupsNegativeVolumesAndDesignOverrides() throws Exception {
        String table = data(true);
        run(2, table.replace("HNF4g KO", "other"), "--profile", "fig2f");
        run(2, table.replaceFirst("s1\\t0\\t[^\\t]+", "s1\t0\t-1"), "--profile", "fig2f");
        run(2, table, "--profile", "fig2f", "--random", "slope");
        run(2, table, "--profile", "fig2f", "--reduced", "intercept,day");
    }

    @Test void unavailableInputAndAllSingletonsSkipWithoutModelTables() throws Exception {
        run(3, null);
        StringBuilder data = new StringBuilder("subject\ttime\tresponse\tintercept\n");
        for (int i = 0; i < 12; i++)
            data.append("id").append(i).append("\t0\t").append(i % 7).append("\t1\n");
        run(3, data.toString());
    }

    @Test void malformedAndRankDeficientInputsFailWithoutModelTables() throws Exception {
        String table = data(false);
        run(2, table.replace("ko_day\n", "day\n"));
        run(2, table.replaceFirst("s1\\t0\\t", "s1\tNaN\t"));
        run(2, table.replaceFirst("s1\\t0\\t[^\\t]+", "s1\t0\tInfinity"));
        run(2, table.replaceFirst("s1\\t0\\t[^\\t]+", "s1\t0\tNA"));
        run(2, table.replaceFirst("s1\\t0\\t[^\\t]+", "s1\t0\t"));
        run(2, table.replaceFirst("s1\\t0\\t", "\t0\t"));
        run(2, table.replaceFirst("\\t1\\t0\\t0\\t0\\n", "\t1\t0\tNA\t0\n"));
        run(2, table + "s11\t0\t3\n");
        run(2, "subject\ttime\tresponse\ns1\t0\t1\ns1\t1\t2\n");
        // ko is exactly collinear with the explicit intercept.
        run(2, table.replaceAll("\\t1\\t[01]\\t([0-4])\\t([0-4])\\n", "\t1\t1\t$1\t$2\n"));
    }

    @Test void invalidMethodRandomStructureAndReducedTermsFailBeforeInference() throws Exception {
        String table = data(false);
        run(2, table, "--method", "ols");
        run(2, table, "--random", "quadratic");
        run(2, table, "--reduced", "intercept,missing");
        run(2, table, "--reduced", "intercept,ko,day,ko_day");
        run(2, table, "--profile", "unknown");
        run(2, table, "--unsupported", "yes");
    }
}
