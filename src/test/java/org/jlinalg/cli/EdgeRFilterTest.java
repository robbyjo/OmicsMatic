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
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class EdgeRFilterTest {
    @TempDir Path root;
    private int runId;

    private Path file(String name, String text) throws IOException {
        return Files.writeString(root.resolve(name), text);
    }

    private Path run(int expected, String operation, Path counts, Object... options) throws IOException {
        Path out = root.resolve("out-" + (++runId));
        invoke(expected, operation, counts, out, options);
        if (expected != 0) {
            assertFalse(Files.exists(out.resolve("counts.tsv")));
            assertFalse(Files.exists(out.resolve("filter.tsv")));
        }
        return out;
    }

    private static void invoke(int expected, String operation, Path counts, Path out, Object... options) {
        var args = new ArrayList<>(List.of(operation, "--counts", counts.toString(), "--out", out.toString()));
        for (Object option : options) args.add(option.toString());
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log, true, UTF_8)) {
            int code = EdgeRNormalizationCli.run(args.toArray(String[]::new), console, console);
            assertEquals(expected, code, () -> args + "\n" + log.toString(UTF_8));
        }
        if (expected != 0)
            assertTrue(log.toString(UTF_8).contains(expected == 3 ? "SKIP3" : "FAIL2"), log::toString);
    }

    private static void decisions(Path out, String... expected) throws IOException {
        var lines = Files.readAllLines(out.resolve("filter.tsv"));
        var header = Arrays.asList(lines.get(0).split("\t", -1));
        int feature = header.indexOf("feature_id"), keep = header.indexOf("keep");
        assertTrue(feature >= 0 && keep >= 0, lines.get(0));
        assertEquals(expected.length + 1, lines.size());
        var retained = new ArrayList<String>();
        for (int i = 0; i < expected.length; i++) {
            String[] fields = lines.get(i + 1).split("\t", -1);
            assertEquals(expected[i], fields[feature] + "=" + fields[keep]);
            if (fields[keep].equals("true")) retained.add(fields[feature]);
        }
        assertEquals(retained, Files.readAllLines(out.resolve("counts.tsv")).stream()
                .skip(1).map(row -> row.split("\t", -1)[0]).toList());
    }

    private static void matrix(Path out, String header, double[]... expected) throws IOException {
        var lines = Files.readAllLines(out.resolve("counts.tsv"));
        assertEquals(header, lines.get(0));
        assertEquals(expected.length + 1, lines.size());
        for (int i = 0; i < expected.length; i++) {
            String[] fields = lines.get(i + 1).split("\t", -1);
            assertArrayEquals(expected[i], Arrays.stream(fields).skip(1).mapToDouble(Double::parseDouble).toArray(), 0);
        }
    }

    @Test void groupSizeAffectsNumberOfSamplesWithoutRequiringOneSpecificGroup() throws IOException {
        // Median library = 100. Both small libraries meet the cutoff with just one count.
        Path counts = file("counts.tsv", "feature_id\ta\tb\tc\td\n"
                + "total14\t1\t1\t12\t0\n"
                + "total15\t1\t1\t13\t0\n"
                + "mixed\t0\t1\t19\t0\n"
                + "one\t0\t0\t18\t19\n");
        Path sizes = file("sizes.tsv", "sample_id\tlibrary_size\na\t10\nb\t10\nc\t190\nd\t190\n");
        Path groups = file("groups.tsv", "sample_id\tgroup\na\tX\nb\tX\nc\tY\nd\tY\n");
        Path result = run(0, "filter", counts, "--rule", "filterByExpr", "--groups", groups, "--libraries", sizes);
        decisions(result, "total14=false", "total15=true", "mixed=true", "one=false");
        matrix(result, "feature_id\ta\tb\tc\td", new double[]{1,1,13,0}, new double[]{0,1,19,0});
    }

    @Test void designUsesReciprocalMaximumLeverageWithoutRoundingDown() throws IOException {
        // For intercept and x=0,1,2,3 the largest hat diagonal is 0.7. Two samples suffice.
        Path counts = file("counts.tsv", "feature_id\ta\tb\tc\td\none\t16\t0\t0\t0\n"
                + "two\t0\t10\t10\t0\nrest\t84\t90\t90\t100\n");
        Path design = file("design.tsv", "sample_id\tconstant\tx\na\t1\t0\nb\t1\t1\nc\t1\t2\nd\t1\t3\n");
        decisions(run(0, "filter", counts, "--rule", "filterByExpr", "--design", design),
                "one=false", "two=true", "rest=true");
    }

    private static String samples(int n) {
        StringBuilder row = new StringBuilder("feature_id");
        for (int i = 1; i <= n; i++) row.append("\ts").append(i);
        return row.append('\n').toString();
    }

    @Test void defaultLargeGroupAndCustomThresholdsApplyToEffectiveSampleCount() throws IOException {
        // Equal library sizes. At n=14 the default effective group size is 10+4*0.7=12.8.
        Path counts = file("counts.tsv", samples(14)
                + "thirteen" + "\t10".repeat(13) + "\t0\n"
                + "twelve" + "\t10".repeat(12) + "\t0\t0\n"
                + "eight" + "\t5".repeat(8) + "\t0".repeat(6) + "\n"
                + "rest" + "\t75".repeat(8) + "\t80".repeat(4) + "\t90\t100\n");
        decisions(run(0, "filter", counts, "--rule", "filterByExpr"),
                "thirteen=true", "twelve=false", "eight=false", "rest=true");
        decisions(run(0, "filter", counts, "--rule", "filterByExpr", "--large-n", 2,
                "--min-prop", 0.5, "--min-count", 5, "--min-total-count", 40),
                "thirteen=true", "twelve=true", "eight=true", "rest=true");
    }

    @Test void p104IncludesFiveAndRequiresFortyPercentWithoutTruncation() throws IOException {
        Path five = file("five.tsv", samples(5) + "a\t5\t5\t1\t1\t1\nb\t9\t4\t1\t1\t1\n");
        Path six = file("six.tsv", samples(6) + "a\t5\t5\t1\t1\t1\t1\nb\t5\t5\t1\t1\t1\t5\n");
        decisions(run(0, "filter", five, "--rule", "p104"), "a=true", "b=false");
        decisions(run(0, "filter", six, "--rule", "p104"), "a=false", "b=true");
    }

    @Test void p182UsesAnAbsoluteNumberOfSamples() throws IOException {
        Path counts = file("counts.tsv", samples(160)
                + "pass" + "\t10".repeat(158) + "\t9\t9\n"
                + "fail" + "\t25".repeat(157) + "\t9\t9\t9\n");
        decisions(run(0, "filter", counts, "--rule", "p182"), "pass=true", "fail=false");
    }

    @Test void p183RequiresBothStrictThresholdsInTheSameSample() throws IOException {
        Path counts = file("counts.tsv", samples(5)
                + "disjoint\t7\t6\t1\t1\t1\nexact\t7\t1\t1\t1\t1\npass\t1\t7\t1\t1\t1\n");
        Path tpm = file("tpm.tsv", samples(5)
                + "disjoint\t0.01\t0.5\t0\t0\t0\nexact\t0.1\t0\t0\t0\t0\npass\t0\t0.10001\t0\t0\t0\n");
        decisions(run(0, "filter", counts, "--rule", "p183", "--tpm", tpm),
                "disjoint=false", "exact=false", "pass=true");
    }

    @Test void p212ExcludesExactlyOneQuarterBelowFiveAndWarnsOnEmptyOutput() throws IOException {
        Path counts = file("counts.tsv", samples(4) + "a\t4\t5\t5\t5\nb\t2\t3\t4\t5\n");
        Path empty = run(0, "filter", counts, "--rule", "p212");
        decisions(empty, "a=false", "b=false");
        matrix(empty, samples(4).stripTrailing());
        assertFalse(Files.readString(empty.resolve("WARNINGS.md")).isBlank());
        Path five = file("five.tsv", samples(5) + "a\t4\t5\t5\t5\t5\nb\t4\t4\t5\t5\t5\n");
        decisions(run(0, "filter", five, "--rule", "p212"), "a=true", "b=false");
    }

    @Test void p237FiltersBeforeMergingAndKeepsFirstAppearanceOrder() throws IOException {
        Path counts = file("counts.tsv", samples(8)
                + "pass\t2\t1\t1\t1\t2\t1\t1\t1\nsingleton\t8\t1\t1\t1\t1\t1\t1\t1\n");
        Path reps = file("reps.tsv", "sample_id\treplicate_id\n"
                + "s1\tZ\ns2\tA\ns3\tJ\ns4\tB\ns5\tZ\ns6\tA\ns7\tJ\ns8\tB\n");
        var sizes = new StringBuilder("sample_id\tlibrary_size\n");
        for (int i = 1; i <= 8; i++) sizes.append("s").append(i).append("\t1000000\n");
        Path libraries = file("sizes.tsv", sizes.toString());
        Path filtered = run(0, "filter", counts, "--rule", "p237", "--libraries", libraries, "--replicates", reps);
        decisions(filtered, "pass=true", "singleton=false");
        String header = "feature_id\tZ\tA\tJ\tB";
        matrix(filtered, header, new double[]{4,2,2,2});
        Path all = run(0, "sum-tech-reps", counts, "--replicates", reps);
        matrix(all, header, new double[]{4,2,2,2}, new double[]{9,2,2,2});
        assertEquals("singleton", Files.readAllLines(all.resolve("counts.tsv")).get(2).split("\t")[0]);
    }

    @Test void rejectsCorruptCountsAndIncongruentTpm() throws IOException {
        for (String data : List.of("feature_id\ta\ta\nx\t1\t2\n", samples(2) + "x\t5\t5\nx\t5\t5\n",
                samples(2) + "x\t-1\t5\n", samples(2) + "x\tNaN\t5\n",
                samples(2) + "x\tInfinity\t5\n", samples(2) + "x\t5\n")) {
            run(2, "filter", file("bad.tsv", data), "--rule", "p104");
        }
        Path counts = file("counts.tsv", samples(2) + "x\t8\t8\ny\t9\t9\n");
        for (String data : List.of("feature_id\ts2\ts1\nx\t1\t1\ny\t2\t2\n",
                samples(2) + "y\t2\t2\nx\t1\t1\n", samples(2) + "x\t1\t1\n",
                samples(2) + "x\t1\t1\ny\t2\t-1\n")) {
            run(2, "filter", counts, "--rule", "p183", "--tpm", file("bad-tpm.tsv", data));
        }
    }

    @Test void rejectsIncompleteReorderedAndDuplicateMetadata() throws IOException {
        Path counts = file("counts.tsv", samples(2) + "x\t8\t8\ny\t9\t9\n");
        for (String mapping : List.of("s2\tA\ns1\tB\n","s1\tA\ns1\tB\n","s1\tA\n","s1\tA\ns3\tB\n")) {
            Path groups = file("groups.tsv", "sample_id\tgroup\n" + mapping);
            Path reps = file("reps.tsv", "sample_id\treplicate_id\n" + mapping);
            run(2, "filter", counts, "--rule", "filterByExpr", "--groups", groups);
            run(2, "sum-tech-reps", counts, "--replicates", reps);
        }
        for (String data : List.of("s2\t10\ns1\t20\n", "s1\t10\ns2\t0\n", "s1\tNaN\ns2\t10\n")) {
            Path sizes = file("libs.tsv", "sample_id\tlibrary_size\n" + data);
            run(2, "filter", counts, "--rule", "p237", "--libraries", sizes);
        }
        Path design = file("design.tsv", "sample_id\tx\ns2\t1\ns1\t1\n");
        run(2, "filter", counts, "--rule", "filterByExpr", "--design", design);
    }

    @Test void refusesIncompatibleFlagsAndOverwritingPreviousResults() throws IOException {
        Path counts = file("counts.tsv", samples(2) + "x\t8\t8\ny\t9\t9\n");
        Path groups = file("groups.tsv", "sample_id\tgroup\ns1\tA\ns2\tA\n");
        Path design = file("design.tsv", "sample_id\tx\ns1\t1\ns2\t1\n");
        Path sizes = file("sizes.tsv", "sample_id\tlibrary_size\ns1\t17\ns2\t17\n");
        run(2, "filter", counts);
        run(2, "filter", counts, "--rule", "filterByExpr", "--groups", groups, "--design", design);
        run(2, "filter", counts, "--rule", "p104", "--min-count", 5);
        run(2, "filter", counts, "--rule", "p212", "--libraries", sizes);
        run(2, "filter", counts, "--rule", "p237", "--tpm", counts);
        run(2, "sum-tech-reps", counts);
        Path out = run(0, "filter", counts, "--rule", "p104");
        byte[] before = Files.readAllBytes(out.resolve("counts.tsv"));
        invoke(2, "filter", counts, out, "--rule", "p237");
        assertArrayEquals(before, Files.readAllBytes(out.resolve("counts.tsv")));
    }

    @Test void missingInputFilesAreSkipped() throws IOException {
        Path absent = root.resolve("missing.tsv");
        Path counts = file("counts.tsv", samples(2) + "x\t9\t10\n");
        run(3, "filter", absent, "--rule", "p104");
        run(3, "filter", counts, "--rule", "p183", "--tpm", absent);
        run(3, "sum-tech-reps", counts, "--replicates", absent);
    }
}
