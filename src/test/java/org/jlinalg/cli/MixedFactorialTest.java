/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class MixedFactorialTest {
    @TempDir Path tmp;

    private static final String ANOVA = "term\tdf\terror_df\tF\tp\tscale";
    private static final String CELLS = "A\tB\tobserved\tmissing\testimate\tse";
    private static final String PAIRS = "family\tfirst\tsecond\tdifference\tse\tdf\tt\tp\tadjusted\tlower\tupper";
    private static final String[] GROUP = {"treated", "control"};
    private static final String[] VISIT = {"8", "2", "11"};
    private static final String[] SUBJECT = {"01", "1", "s3", "s4", "s5", "s6"};
    // Large differences between subjects, with variation within each profile as well.
    private static final int[][] VALUES = {
        {4, 7, 9}, {9, 10, 16}, {11, 15, 17}, {16, 18, 18}, {22, 26, 30}, {26, 27, 32},
        {6, 6, 3}, {8, 11, 10}, {14, 12, 12}, {15, 18, 14}, {21, 22, 18}, {23, 22, 21}
    };

    private static String data(boolean sharedBlocks) {
        var table = new StringBuilder("subject\tA\tB\tvalue\n");
        for (int i = 0; i < VALUES.length; i++) {
            int a = i / SUBJECT.length;
            String subject = (sharedBlocks || a == 0 ? "" : "c") + SUBJECT[i % SUBJECT.length];
            for (int b = 0; b < VISIT.length; b++)
                table.append(subject).append('\t').append(GROUP[a]).append('\t')
                        .append(VISIT[b]).append('\t').append(VALUES[i][b]).append('\n');
        }
        return table.toString();
    }

    private Path run(int code, String data, String... flags) throws IOException {
        Path out = tmp.resolve("fit " + UUID.randomUUID());
        execute(code, out, data, flags);
        return out;
    }

    private void execute(int code, Path out, String data, String... flags) throws IOException {
        boolean existed = Files.exists(out);
        Path file = data == null ? tmp.resolve("absent.tsv")
                : Files.writeString(Files.createTempFile(tmp, "mixed input ", ".tsv"), data);
        var args = new ArrayList<>(List.of("factorial", "mixed", "--input", file.toString(),
                "--out", out.toString(), "--no-log", "--no-config"));
        args.addAll(List.of(flags));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            int actual = JLinAlgCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(code, actual, () -> log.toString(UTF_8));
        }
        if (code == 0) {
            for (String name : List.of("anova.tsv", "model.tsv", "cells.tsv"))
                assertTrue(Files.isRegularFile(out.resolve(name)), name);
        } else {
            String keyword = code == 2 ? "FAIL2" : "SKIP3";
            assertTrue(log.toString(UTF_8).contains(keyword), () -> log.toString(UTF_8));
            if (existed) return;
            if (code == 3) assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(keyword));
            if (Files.exists(out)) try (var paths = Files.list(out)) {
                assertFalse(paths.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
    }

    private static List<String[]> table(Path out, String name, String header) throws IOException {
        var lines = Files.readAllLines(out.resolve(name + ".tsv"));
        assertEquals(header, lines.get(0));
        int width = header.split("\t").length;
        var rows = new ArrayList<String[]>();
        for (String line : lines.subList(1, lines.size())) {
            String[] row = line.split("\t", -1);
            assertEquals(width, row.length, line);
            rows.add(row);
        }
        return rows;
    }

    private static double number(String[] row, int index) {
        double x = Double.parseDouble(row[index]);
        assertTrue(Double.isFinite(x), () -> Arrays.toString(row));
        return x;
    }

    private static List<RepeatedFactorial.Effect> balancedReference() throws IOException {
        var rows = data(false).lines().skip(1).map(line -> line.split("\t"))
                .map(r -> new RepeatedFactorial.Row(r[0], r[1], r[2], Double.parseDouble(r[3]))).toList();
        return RepeatedFactorial.fit(rows, false).effects();
    }

    @Test void completeBalancedProfilesAgreeWithUncorrectedRepeatedAnova() throws IOException {
        var expected = balancedReference();
        // Both error strata have positive variance and the random intercept is interior.
        assertTrue(expected.get(0).errorSS() / expected.get(0).errorDf()
                > expected.get(1).errorSS() / expected.get(1).errorDf());
        for (String method : List.of("satterthwaite", "kenward-roger")) {
            Path out = run(0, data(false), "--df", method);
            var effects = table(out, "anova", ANOVA);
            assertEquals(3, effects.size());
            for (var ref : expected) {
                String[] r = effects.stream().filter(v -> v[0].equals(ref.term())).findFirst().orElseThrow();
                assertEquals(ref.df(), number(r, 1), 1e-10);
                assertEquals(ref.errorDf(), number(r, 2), 2e-4);
                assertEquals(ref.f(), number(r, 3), 1e-5 * Math.max(1, ref.f()));
                assertEquals(ref.p(), number(r, 4), 1e-6);
                assertEquals(1, number(r, 5), 1e-6);
            }
        }
    }

    @Test void categoricalLevelsKeepFirstOccurrenceAndDistinctSubjectIds() throws IOException {
        var cells = table(run(0, data(false)), "cells", CELLS);
        assertEquals(6, cells.size());
        assertEquals(List.of(GROUP), cells.stream().map(c -> c[0]).distinct().toList());
        for (int a = 0; a < GROUP.length; a++) {
            String group = GROUP[a];
            var inGroup = cells.stream().filter(r -> r[0].equals(group)).toList();
            assertEquals(List.of(VISIT), inGroup.stream().map(c -> c[1]).toList());
            for (int b = 0; b < VISIT.length; b++) {
                String[] cell = inGroup.get(b);
                assertEquals(SUBJECT.length, number(cell, 2));
                assertEquals(0, number(cell, 3));
                double sum = 0;
                for (int s = 0; s < SUBJECT.length; s++) sum += VALUES[a * SUBJECT.length + s][b];
                assertEquals(sum / SUBJECT.length, number(cell, 4), 1e-8);
                assertTrue(number(cell, 5) > 0);
            }
        }
    }

    @Test void missingVisitsAndExplicitNAKeepAllObservedMeasurements() throws IOException {
        String missing = "s3\ttreated\t2\t15\n";
        String oneVisit = data(false).replace("c1\tcontrol\t2\t11\n", "").replace("c1\tcontrol\t11\t10\n", "");
        Path absent = run(0, oneVisit.replace(missing, ""));
        Path explicit = run(0, oneVisit.replace(missing, "s3\ttreated\t2\tNA\n"), "--df", "satterthwaite");
        for (String name : List.of("anova.tsv", "cells.tsv"))
            assertEquals(Files.readAllLines(absent.resolve(name)), Files.readAllLines(explicit.resolve(name)));
        var cells = table(absent, "cells", CELLS);
        assertEquals(6, cells.size());
        assertEquals(33, cells.stream().mapToDouble(r -> number(r, 2)).sum());
        assertEquals(3, cells.stream().mapToDouble(r -> number(r, 3)).sum());
        for (String[] cell : cells) {
            assertEquals(6, number(cell, 2) + number(cell, 3));
            assertTrue(number(cell, 5) > 0);
        }
        assertFalse(Files.readString(absent.resolve("WARNINGS.md")).isBlank());
    }

    @Test void crossingGroupLevelsRequiresAnExplicitBlockDesign() throws IOException {
        String shared = data(true);
        run(2, shared);
        Path out = run(0, shared, "--design", "block", "--compare", "A", "--adjust", "none");
        var pairs = table(out, "pairs", PAIRS);
        assertEquals(1, pairs.size());
        String[] r = pairs.get(0);
        assertEquals(number(r, 3) / number(r, 4), number(r, 6), 1e-9);
        assertEquals(number(r, 7), number(r, 8), 1e-12);
    }

    @Test void comparisonsUseTheDeclaredMultiplicityFamily() throws IOException {
        for (String family : List.of("separate", "joint")) {
            Path out = run(0, data(false), "--compare", "A-within-B", "--family", family,
                    "--df", "legacy", "--adjust", "bonferroni");
            var pairs = table(out, "pairs", PAIRS);
            assertEquals(3, pairs.size());
            int count = family.equals("joint") ? 3 : 1;
            for (String[] pair : pairs) {
                double p = number(pair, 7);
                assertTrue(p >= 0 && p <= 1);
                assertEquals(Math.min(1, count * p), number(pair, 8), 1e-12);
                assertTrue(number(pair, 9) < number(pair, 3) && number(pair, 3) < number(pair, 10));
            }
        }
    }

    @Test void holmSidakUsesRankedStepDownProbabilitiesWithinEachGroup() throws IOException {
        Path out = run(0, data(false), "--compare", "B-within-A", "--family", "separate",
                "--adjust", "holm-sidak");
        var pairs = table(out, "pairs", PAIRS);
        assertEquals(6, pairs.size());
        var byFamily = new LinkedHashMap<String, List<String[]>>();
        for (var pair : pairs) byFamily.computeIfAbsent(pair[0], key -> new ArrayList<>()).add(pair);
        assertEquals(2, byFamily.size());
        for (var family : byFamily.values()) {
            assertEquals(3, family.size());
            family.sort(Comparator.comparingDouble(r -> number(r, 7)));
            double previous = 0;
            for (int i = 0; i < family.size(); i++) {
                String[] row = family.get(i);
                double p = number(row, 7);
                previous = Math.max(previous, 1 - Math.pow(1 - p, family.size() - i));
                assertEquals(previous, number(row, 8), 1e-12);
            }
        }
    }

    @Test void tukeyContrastsWithinGroupsUseTheRepeatedMeasuresError() throws IOException {
        Path out = run(0, data(false), "--compare", "B-within-A", "--adjust", "tukey");
        var pairs = table(out, "pairs", PAIRS);
        assertEquals(6, pairs.size());
        var b = balancedReference().get(1);
        double se = Math.sqrt(2 * b.errorSS() / b.errorDf() / SUBJECT.length);
        for (String[] r : pairs) {
            assertEquals(se, number(r, 4), 1e-5);
            assertEquals(b.errorDf(), number(r, 5), 2e-4);
            assertTrue(number(r, 8) + 1e-8 >= number(r, 7));
        }
    }

    @Test void inconsistentSubjectsDuplicatesAndEmptyCellsAreRejected() throws IOException {
        String input = data(false);
        run(2, input + "01\ttreated\t8\t9\n");
        run(2, input + "01\ttreated\t8\tNA\n");
        run(2, input.replace("s6\ttreated\t11", "s6\tcontrol\t11"));
        run(2, input.replaceAll("(?m)^\\S+\\tcontrol\\t11\\t\\d+\\n", ""));
        run(2, input.replace("subject\t", "id\t"));
        for (String bad : List.of("NaN", "Inf", "invalid"))
            run(2, input.replace("01\ttreated\t8\t4\n", "01\ttreated\t8\t" + bad + "\n"));
    }

    @Test void invalidOptionsNeverPublishPartialResults() throws IOException {
        String input = data(false);
        for (String alpha : List.of("0", "1", "NaN")) run(2, input, "--alpha", alpha);
        run(2, input, "--design", "unknown");
        run(2, input, "--df", "approx");
        run(2, input, "--compare", "bad");
        run(2, input, "--compare", "A", "--adjust", "bad");
        run(2, input, "--compare", "B-within-A", "--family", "bad");
    }

    @Test void missingInputSkipsAndExistingOutputIsProtected() throws IOException {
        run(3, null);
        Path out = run(0, data(false));
        byte[] original = Files.readAllBytes(out.resolve("anova.tsv"));
        execute(2, out, data(true), "--design", "block");
        assertArrayEquals(original, Files.readAllBytes(out.resolve("anova.tsv")));
    }
}
