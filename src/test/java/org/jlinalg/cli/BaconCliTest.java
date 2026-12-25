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

final class BaconCliTest {
    @TempDir Path dir;
    private int attempt;
    private static final String EFFECTS = "id\tb\tse\n";
    private static final String Z = "id\tz\n";
    private static final String[] REPLAY = {"--bias", "0.15", "--inflation", "1.2"};

    private Path run(int exit, String data, String... flags) throws Exception {
        String name = "trial" + ++attempt;
        Path input = dir.resolve(name + ".tsv"), out = dir.resolve(name);
        if (data != null) Files.writeString(input, data);
        var args = new ArrayList<>(List.of("--input", input.toString(), "--out", out.toString()));
        Collections.addAll(args, flags);
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int actual = BaconCli.run(args.toArray(String[]::new), stream, stream);
            String message = bytes.toString(UTF_8);
            assertEquals(exit, actual, message);
            if (exit != 0) {
                String tag = exit == 3 ? "SKIP3" : "FAIL2";
                assertTrue(message.contains(tag), message);
                assertFalse(Files.exists(out.resolve("adjusted.tsv")));
                assertFalse(Files.exists(out.resolve("trace.tsv")));
                if (Files.isRegularFile(out.resolve("WARNINGS.md")))
                    assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(tag));
            }
        }
        return out;
    }

    private static List<Map<String,String>> read(Path file) throws IOException {
        var result = new ArrayList<Map<String,String>>();
        var tsv = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get();
        try (var input = Files.newBufferedReader(file); var parser = tsv.parse(input)) {
            for (var row : parser) {
                assertTrue(row.isConsistent());
                result.add(row.toMap());
            }
        }
        return result;
    }

    private static Map<String,String> fit(Path out) throws IOException {
        var rows = read(out.resolve("fit.tsv"));
        assertEquals(1, rows.size());
        return rows.get(0);
    }

    private static double number(Map<String,String> row, String name) {
        double x = Double.parseDouble(row.get(name));
        assertTrue(Double.isFinite(x), row.toString());
        return x;
    }

    @Test void fixedCorrectionUsesTheUnadjustedStandardErrorAndTwoSidedTails() throws Exception {
        // z = 2.55, -2.25 and 0.15 transform to 2, -2 and 0.
        var out = run(0, EFFECTS + "c\t5.1\t2\na\t-0.5625\t0.25\nb\t0.075\t0.5\n",
                "--bias", "0.15", "--inflation", "1.2", "--threshold", "0.05");
        var meta = fit(out);
        assertEquals("fixed", meta.get("mode"));
        assertEquals(0.15, number(meta, "bias"));
        assertEquals(1.2, number(meta, "inflation"));
        assertEquals("3", meta.get("n"));
        assertEquals("3", meta.get("used"));
        assertEquals("2", meta.get("significant"));
        assertFalse(Files.exists(out.resolve("trace.tsv")));
        var scores = read(out.resolve("adjusted.tsv"));
        assertEquals(List.of("c", "a", "b"), scores.stream().map(r -> r.get("id")).toList());
        double[] raw = {2.55, -2.25, 0.15}, z = {2, -2, 0};
        double[] b = {4.8, -0.6, 0}, se = {2.4, 0.3, 0.6};
        for (int i = 0; i < scores.size(); i++) {
            var row = scores.get(i);
            assertEquals(raw[i], number(row, "z"), 1e-14);
            assertEquals(z[i], number(row, "z_INF"), 1e-14);
            assertEquals(b[i], number(row, "beta_INF"), 1e-14);
            assertEquals(se[i], number(row, "se_INF"), 1e-14);
            assertEquals(i == 2 ? 1 : .04550026389635842, number(row, "P_INF"), 1e-14);
            assertEquals(Boolean.toString(i != 2), row.get("significant"));
        }
    }

    @Test void zOnlyKeepsUnavailableEffectsAndComputesSmallProbabilitiesWithoutCancellation() throws Exception {
        var out = run(0, Z + "high\t10\nlow\t-10\nmiddle\t0\n", "--bias", "0", "--inflation", "1");
        var scores = read(out.resolve("adjusted.tsv"));
        for (var row : scores) {
            assertEquals("NA", row.get("beta_INF"));
            assertEquals("NA", row.get("se_INF"));
            assertEquals(number(row, "z"), number(row, "z_INF"));
        }
        for (var row : scores.subList(0, 2)) {
            assertEquals(1.5239706048321186e-23, number(row, "P_INF"), 1e-34);
            assertEquals("true", row.get("significant"));
        }
        assertEquals("false", scores.get(2).get("significant"));
    }

    @Test void significanceRequiresStrictlySmallerP() throws Exception {
        String data = Z + "equal\t2\nsmaller\t3\nlarger\t1\n";
        var baseline = run(0, data, REPLAY);
        String p = read(baseline.resolve("adjusted.tsv")).get(0).get("P_INF");
        var out = run(0, data, "--bias", "0.15", "--inflation", "1.2", "--threshold", p);
        var scores = read(out.resolve("adjusted.tsv"));
        assertEquals(List.of("false", "true", "false"), scores.stream().map(r -> r.get("significant")).toList());
        assertEquals("1", fit(out).get("significant"));
    }

    @Test void missingMeasurementsRequireAnExplicitPolicyAndKeepTheirIdentifiers() throws Exception {
        String data = EFFECTS + "b\tNA\t1\nc\t0.2\t0.1\nd\t0.3\tNA\ne\t-1.5\t0.15\n";
        run(2, data, REPLAY);
        var out = run(0, data, "--bias", "0.15", "--inflation", "1.2", "--exclude-na", "true");
        var scores = read(out.resolve("adjusted.tsv"));
        assertEquals(List.of("b", "c", "d", "e"), scores.stream().map(r -> r.get("id")).toList());
        for (int index : List.of(0, 2)) {
            var row = scores.get(index);
            for (String field : List.of("z", "z_INF", "P_INF", "significant"))
                assertEquals("NA", row.get(field));
        }
        assertEquals("4", fit(out).get("n"));
        assertEquals("2", fit(out).get("used"));
        assertEquals("1", fit(out).get("significant"));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void p173UsesProbeAsKeyAndStartsFromTheRawStatistics() throws Exception {
        String csv = "\"\",\"Chr\",\"Probe\",\"bp\",\"Gene\",\"Orientation\",\"b\",\"se\",\"p\","
                + "\"NMISS\",\"beta_INF\",\"P_INF\",\"se_INF\"\n"
                + "\"1\",1,\"cgA\",123,\"GENE1,GENE2\",\"+\",2.55,1,0.01,17304,-100,1e-80,48\n"
                + "\"2\",2,\"cgB\",456,\"GENE3\",\"-\",0.15,1,0.88,17304,99,1e-90,17\n";
        var out = run(0, csv, "--format", "p173", "--bias", "0.15", "--inflation", "1.2");
        var scores = read(out.resolve("adjusted.tsv"));
        assertEquals(List.of("cgA", "cgB"), scores.stream().map(r -> r.get("id")).toList());
        assertEquals(2, number(scores.get(0), "z_INF"), 1e-14);
        assertEquals(2.4, number(scores.get(0), "beta_INF"), 1e-14);
        assertEquals(1.2, number(scores.get(0), "se_INF"), 1e-14);
        assertEquals(1, number(scores.get(1), "P_INF"), 1e-14);
        run(2, csv.replace("cgB", "cgA"), "--format", "p173", "--bias", "0.15", "--inflation", "1.2");
    }

    private static String synthetic(boolean effects) {
        var text = new StringBuilder(effects ? EFFECTS : Z);
        var rng = new Random(187);
        for (int i = 0; i < 512; i++) {
            double shift = switch (i % 16) {
                case 0 -> 3.8;
                case 1 -> -4.1;
                default -> 0.2;
            };
            double z = shift + 1.1 * rng.nextGaussian();
            text.append("p").append(i).append('\t');
            if (effects) text.append(z * .5).append("\t0.5");
            else text.append(z);
            text.append('\n');
        }
        return text.toString();
    }

    @Test void bothSamplersReproduceTheSameTraceAndAllowFixedReplay() throws Exception {
        String z = synthetic(false), effects = synthetic(true);
        for (String bins : List.of("64", "none")) {
            String[] settings = {"--seed", "17", "--iterations", "160", "--burnin", "40",
                    "--bins", bins, "--trim", "0.999", "--level", "0.05"};
            var first = run(0, z, settings);
            var again = run(0, z, settings);
            var paired = run(0, effects, settings);
            var meta = fit(first);
            assertEquals("estimated", meta.get("mode"));
            assertEquals("512", meta.get("n"));
            assertTrue(number(meta, "inflation") > 0);
            assertFalse(read(first.resolve("trace.tsv")).isEmpty());
            for (String file : List.of("fit.tsv", "trace.tsv", "adjusted.tsv"))
                assertEquals(-1L, Files.mismatch(first.resolve(file), again.resolve(file)), file);
            assertEquals(-1L, Files.mismatch(first.resolve("trace.tsv"), paired.resolve("trace.tsv")));
            var replay = run(0, effects, "--bias", meta.get("bias"), "--inflation", meta.get("inflation"));
            var rows = read(paired.resolve("adjusted.tsv"));
            var expected = read(replay.resolve("adjusted.tsv"));
            assertEquals(512, rows.size());
            assertEquals(expected.size(), rows.size());
            for (int i = 0; i < rows.size(); i++) {
                var row = rows.get(i);
                assertEquals("p" + i, row.get("id"));
                assertEquals(number(row, "beta_INF") / number(row, "se_INF"), number(row, "z_INF"), 1e-12);
                for (String k : List.of("beta_INF", "se_INF", "P_INF", "z_INF"))
                    assertEquals(number(expected.get(i), k), number(row, k), 1e-12, bins + "/" + k);
            }
        }
    }

    @Test void excludingNaForEstimationDoesNotShiftInputRowsOrAlterTrace() throws Exception {
        String source = synthetic(false);
        String[] settings = {"--seed", "7", "--iterations", "120", "--burnin", "30",
                "--bins", "48", "--exclude-na", "true"};
        var base = run(0, source, settings);
        var missing = run(0, source.replace("p5\t", "absent\tNA\np5\t"), settings);
        assertEquals(-1L, Files.mismatch(base.resolve("trace.tsv"), missing.resolve("trace.tsv")));
        var scores = read(missing.resolve("adjusted.tsv"));
        assertEquals(513, scores.size());
        assertEquals("absent", scores.get(5).get("id"));
        assertEquals("NA", scores.get(5).get("significant"));
        assertEquals("p5", scores.get(6).get("id"));
    }

    @Test void unusableEstimationOrMissingInputSkipsWithoutPublishingResults() throws Exception {
        var constant = new StringBuilder(Z);
        for (int i = 0; i < 128; i++) constant.append("p").append(i).append("\t0.75\n");
        for (String bins : List.of("32", "none")) {
            var out = run(3, constant.toString(), "--bins", bins, "--iterations", "40", "--burnin", "10");
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        }
        run(3, null, REPLAY);
    }

    @Test void rejectsDuplicateKeysInvalidStandardErrorsAndNonfiniteValues() throws Exception {
        for (String malformed : List.of(Z + "a\t1\na\t2\n", Z + "a\t1\na2\tInfinity\n", Z + "a\t-Inf\n",
                EFFECTS + "a\t0.3\t0\n", EFFECTS + "a\t0.3\t-2\n", EFFECTS + "a\t0.3\tInfinity\n",
                EFFECTS + "a\tNaN\t1\n", EFFECTS + "a\t0.1\n", "id\tb\na\t1\n", Z + "a\tbad\n"))
            run(2, malformed, REPLAY);
        run(2, EFFECTS + "x\t2\t1\ny\t3\t-1\n", "--bias", "0", "--inflation", "1", "--exclude-na", "true");
    }

    @Test void rejectsPartialReplayConflictsAndMalformedFittingOptions() throws Exception {
        String data = synthetic(false);
        for (String[] flags : new String[][]{
                {"--bias", "0.2"}, {"--inflation", "1"},
                {"--bias", "0", "--inflation", "0"}, {"--bias", "0.2", "--inflation", "-1"},
                {"--bias", "NaN", "--inflation", "1"}, {"--bias", "0", "--inflation", "Infinity"},
                {"--bias", "0", "--inflation", "1", "--seed", "1"},
                {"--bias", "0", "--inflation", "1", "--bins", "none"},
                {"--iterations", "30", "--burnin", "30"}, {"--iterations", "0"}, {"--burnin", "-1"},
                {"--trim", "0.4"}, {"--level", "-1"}, {"--threshold", "1.1"},
                {"--bins", "-1"}, {"--bins", "unknown"}, {"--exclude-na", "yes"},
                {"--seed", "abc"}, {"--seed", "1", "--seed", "2"}, {"--unsupported", "3"}})
            run(2, data, flags);
    }

    @Test void binnedExtremeTailsPreserveTheR461DrawSequence() throws Exception {
        // First iteration of tools/literature/ewas/reference.R. A tiny third
        // component at bin 932 can change how many binomial draws are used.
        var text = new StringBuilder(EFFECTS);
        for (int i = 1; i <= 4000; i++) {
            double p = (((i - 1) * 37) % 4000 + .5) / 4000;
            double z = .15 + 1.12 * jdistlib.Normal.quantile(p, 0, 1, true, false);
            if (i % 23 == 1) z += 4;
            if (i % 23 == 2) z -= 4;
            if (i == 3) z = 9.1;
            if (i == 4) z = -9.2;
            double se = (5 + (i * 17) % 19) / 100.0;
            text.append("probe").append(i).append('\t').append(z * se).append('\t').append(se).append('\n');
        }
        var out = run(0, text.toString(), "--seed", "173", "--iterations", "2", "--burnin", "1");
        var first = read(out.resolve("trace.tsv")).get(0);
        assertEquals(.96652013664888736, number(first, "p.0"), 1e-13);
        assertEquals(.13437484634971056, number(first, "mu.0"), 1e-13);
        assertEquals(1.3059264980909076, number(first, "sigma.0"), 1e-13);
    }
}
