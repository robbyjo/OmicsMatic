/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class PlinkQuantitativeBatchTest {
    @TempDir Path root;
    private static final int N = 81;
    private static final String[] FORWARD = {
            "--initial-p", "1e-12", "--conditional-p", "1e-14", "--max-steps", "2"
    };

    // A balanced 3x3x3x3 design before marker-specific missing calls.
    @BeforeEach void makePanel() throws IOException {
        var fam = new StringBuilder();
        for (int i = 0; i < N; i++) fam.append(id(i)).append("\t0\t0\t1\t-9\n");
        Files.writeString(root.resolve("panel.fam"), fam);
        var bim = new StringBuilder();
        var bed = new ByteArrayOutputStream();
        bed.writeBytes(new byte[] {0x6c, 0x1b, 1});
        int marker = 0, divisor = 1;
        for (var name : List.of("left", "right", "fixed", "other")) {
            bim.append("1 ").append(name).append(" 0 ").append(100 + marker).append(" A G\n");
            for (int s = 0; s < N; s += 4) {
                int packed = 0;
                for (int i = s; i < Math.min(N, s + 4); i++) {
                    int code = i == marker ? 1 : switch (i / divisor % 3) {
                        case 0 -> 3;
                        case 1 -> 2;
                        default -> 0;
                    };
                    packed |= code << (2 * (i - s));
                }
                bed.write(packed);
            }
            divisor *= 3;
            marker++;
        }
        Files.writeString(root.resolve("panel.bim"), bim);
        Files.write(root.resolve("panel.bed"), bed.toByteArray());
        Files.writeString(root.resolve("fixed.txt"), "fixed\n");
    }

    private static String id(int i) { return "F" + i / 9 + "\tI" + i % 9; }

    private Path cohort(String... names) throws IOException {
        var text = new StringBuilder("fid\tiid\tage\t" + String.join("\t", names) + "\n");
        // Reverse the cohort and repeat IIDs across families to check exact alignment.
        for (int i = N - 1; i >= 0; i--) {
            text.append(id(i)).append('\t').append(i == 5 ? "NA" : Integer.toString(i % 7));
            for (String name : names) {
                String value = switch (name) {
                    case "alpha" -> i == 3 ? "NA" : Double.toString(5 + 2 * (i % 3) + (i * 37 % 31) * .007);
                    case "beta" -> i == 4 || i == 11 || i == 31 ? "NA"
                            : Double.toString(9 - 2 * (i / 3 % 3) + (i * 17 % 29) * .009);
                    case "flat" -> "4";
                    case "empty" -> "NA";
                    case "tiny" -> i < 3 ? Integer.toString(i * i + 1) : "NA";
                    default -> throw new AssertionError(name);
                };
                text.append('\t').append(value);
            }
            text.append('\n');
        }
        return Files.writeString(root.resolve(String.join("-", names) + ".tsv"), text);
    }

    private Path run(int code, String name, String model, String transform, Path cohort, String... extra) {
        Path dir = root.resolve(name);
        var args = new ArrayList<>(List.of("--task", "quantitative", "--engine", "native", "--model", model,
                "--cohort", cohort.toString(), "--covariates", "age", "--missing", "exclude",
                "--transform", transform, "--bfile", root.resolve("panel").toString(), "--genome-build", "GRCh37",
                "--out", dir.toString()));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes)) {
            assertEquals(code, PlinkToolsCli.run(args.toArray(String[]::new), stream, stream), bytes::toString);
        }
        if (code != 0) {
            assertTrue(bytes.toString().contains(code == 3 ? "SKIP3" : "FAIL2"), bytes::toString);
            assertTrue(Files.exists(dir.resolve("WARNINGS.md")));
            for (var f : List.of("traits", "results", "rounds", "conditions", "issues", "covariates", "transformed"))
                assertFalse(Files.exists(dir.resolve(f + ".tsv")), f);
        }
        return dir;
    }

    private static List<String> rows(Path out, String file, String trait) throws IOException {
        return Files.readAllLines(out.resolve(file + ".tsv")).stream().skip(1)
                .filter(line -> line.startsWith(trait + "\t")).toList();
    }

    // Every result and selection must be reproducible with a standalone single-trait run.
    private static void compare(Path batch, Path single, String trait) throws IOException {
        for (String file : List.of("results", "rounds", "conditions", "covariates", "issues", "traits")) {
            var lines = Files.readAllLines(single.resolve(file + ".tsv"));
            String prefix = file.equals("conditions") ? trait + "\t" : "";
            var expected = lines.stream().skip(1).map(line -> prefix + line).toList();
            var observed = rows(batch, file, trait);
            assertEquals((file.equals("conditions") ? "trait\t" : "") + lines.get(0),
                    Files.readAllLines(batch.resolve(file + ".tsv")).get(0));
            assertEquals(expected, observed, trait + " " + file);
        }
        if (Files.exists(single.resolve("transformed.tsv"))) {
            var wide = Files.readAllLines(batch.resolve("transformed.tsv"));
            var narrow = Files.readAllLines(single.resolve("transformed.tsv"));
            int column = List.of(wide.get(0).split("\t")).indexOf(trait);
            assertTrue(column >= 2);
            assertEquals(narrow.size(), wide.size());
            for (int i = 1; i < wide.size(); i++) {
                var data = wide.get(i).split("\t");
                assertEquals(narrow.get(i), data[0] + "\t" + data[1] + "\t" + data[column]);
            }
        }
    }

    @Test void scanUsesTraitSpecificSamplesAndOneResultPerTest() throws Exception {
        var out = run(0, "both", "scan-all", "none", cohort("beta", "alpha"));
        for (var t : List.of("alpha", "beta")) {
            compare(out, run(0, t, "scan", "none", cohort(t)), t);
            assertEquals(4, rows(out, "results", t).size());
        }
        assertEquals(9, Files.readAllLines(out.resolve("results.tsv")).size());
        assertEquals("alpha\t81\t79\t2\tOK", rows(out, "traits", "alpha").get(0));
        assertEquals("beta\t81\t77\t4\tOK", rows(out, "traits", "beta").get(0));
        var left = rows(out, "results", "alpha").get(0).split("\t");
        assertEquals("left", left[4]);
        assertEquals("78", left[7]);
        assertEquals("75", left[8]);
        assertTrue(Double.parseDouble(left[9]) > 1.8);
        var right = rows(out, "results", "beta").get(1).split("\t");
        assertEquals("right", right[4]);
        assertEquals("76", right[7]);
        assertTrue(Double.parseDouble(right[9]) < -1.8);
    }

    @Test void rankOncePerTraitBeforeRemovingMissingCallsAndConditioning() throws Exception {
        for (var rank : List.of("midpoint", "blom")) {
            String[] opts = {"--rank-method", rank, "--condition-list", root.resolve("fixed.txt").toString()};
            var out = run(0, rank, "scan-all", "log-residual-int", cohort("alpha", "beta"), opts);
            for (var t : List.of("alpha", "beta")) {
                compare(out, run(0, rank + t, "scan", "log-residual-int", cohort(t), opts), t);
                assertEquals(List.of(t + "\t1\t1\tfixed"), rows(out, "conditions", t));
                assertEquals(3, rows(out, "results", t).size());
            }
            var r = rows(out, "results", "alpha").get(0).split("\t");
            assertEquals("77", r[7]);
            assertEquals("74", r[8]);
            assertFalse(Files.readAllLines(out.resolve("transformed.tsv")).get(3).contains("NA"));
        }
    }

    @Test void stepwiseLeadsAndSubsequentModelsAreIndependent() throws Exception {
        var out = run(0, "both", "stepwise-all", "none", cohort("alpha", "beta"), FORWARD);
        for (var t : List.of("alpha", "beta")) {
            compare(out, run(0, t, "stepwise", "none", cohort(t), FORWARD), t);
            var rounds = rows(out, "rounds", t);
            String lead = t.equals("alpha") ? "left" : "right";
            assertEquals(lead, rounds.get(0).split("\t")[6]);
            assertTrue(rounds.get(0).endsWith("\tADD"));
            assertTrue(rounds.get(1).endsWith("\tSTOP_THRESHOLD"));
            assertEquals(List.of(t + "\t2\t1\t" + lead), rows(out, "conditions", t));
        }
    }

    @Test void eachForwardSearchStartsFromTheSameFixedSet() throws Exception {
        String[] opts = {"--initial-p", "1e-200", "--conditional-p", "1", "--max-steps", "1",
                "--condition-list", root.resolve("fixed.txt").toString()};
        var out = run(0, "both", "stepwise-all", "none", cohort("beta", "alpha"), opts);
        for (var t : List.of("beta", "alpha")) {
            compare(out, run(0, t, "stepwise", "none", cohort(t), opts), t);
            String lead = t.equals("alpha") ? "left" : "right";
            var rounds = rows(out, "rounds", t);
            assertTrue(rounds.get(1).endsWith("\tSTEP_LIMIT"));
            assertEquals(List.of(t + "\t1\t1\tfixed", t + "\t2\t1\tfixed", t + "\t2\t2\t" + lead),
                    rows(out, "conditions", t));
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("STEP_LIMIT"));
    }

    @Test void failedPreparationsHaveNoTestsAndDoNotShiftTraitIndices() throws Exception {
        String[] opts = {"--rank-method", "blom"};
        var out = run(0, "mix", "scan-all", "residual-int", cohort("empty", "alpha", "flat", "beta"), opts);
        for (var t : List.of("alpha", "beta"))
            compare(out, run(0, t, "scan", "residual-int", cohort(t), opts), t);
        for (var t : List.of("empty", "flat")) {
            assertTrue(rows(out, "traits", t).get(0).endsWith("\tUNREPORTABLE"));
            assertEquals(1, rows(out, "issues", t).size());
            for (var name : List.of("results", "rounds", "conditions", "covariates"))
                assertTrue(rows(out, name, t).isEmpty());
        }
        for (var line : Files.readAllLines(out.resolve("transformed.tsv")).subList(1, N + 1)) {
            var fields = line.split("\t");
            assertEquals("NA", fields[2]);
            assertEquals("NA", fields[4]);
        }
    }

    @Test void noUsableMarkerForOneTraitDoesNotInvalidateItsSibling() throws Exception {
        var out = run(0, "pair", "stepwise-all", "none", cohort("tiny", "beta"), FORWARD);
        compare(out, run(0, "solo", "stepwise", "none", cohort("beta"), FORWARD), "beta");
        assertTrue(rows(out, "rounds", "tiny").get(0).endsWith("\tNO_USABLE_TESTS"));
        assertEquals(4, rows(out, "issues", "tiny").size());
        assertTrue(rows(out, "results", "tiny").isEmpty());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_USABLE_TESTS"));
    }

    @Test void aSingleTraitCanUseEitherBatchMode() throws Exception {
        var input = cohort("beta");
        compare(run(0, "wide", "scan-all", "log", input), run(0, "solo", "scan", "log", input), "beta");
        compare(run(0, "steps", "stepwise-all", "none", input, FORWARD),
                run(0, "single", "stepwise", "none", input, FORWARD), "beta");
    }

    @Test void allFailuresAndMissingCohortsProduceNoReports() throws Exception {
        run(2, "no-prep", "scan-all", "residual-int", cohort("empty", "flat"), "--rank-method", "midpoint");
        run(2, "no-tests", "stepwise-all", "none", cohort("tiny", "empty"), FORWARD);
        run(3, "absent", "scan-all", "none", root.resolve("missing.tsv"));
    }

    @Test void singleModesStillRequireOneTraitAndSwitchesStayModelSpecific() throws Exception {
        var input = cohort("alpha", "beta");
        run(2, "single", "scan", "none", input);
        run(2, "forward", "stepwise", "none", input, FORWARD);
        run(2, "extra", "scan-all", "none", input, FORWARD);
        run(2, "missing", "stepwise-all", "none", input);
        run(2, "rank", "scan-all", "residual-int", input);
        run(2, "spurious", "scan-all", "none", input, "--rank-method", "midpoint");
    }
}
