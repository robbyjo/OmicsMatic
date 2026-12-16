/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PicsCliTest {
    @TempDir Path tmp;
    private static final String INFO = "signal\tlead\tneglog10p\nA\tlead\t10\n";
    private static final String HEAD = "signal\tlead\tvariant\tr2\n";
    private static final String SELF = "A\tlead\tlead\t1\n";
    private static final String DOSES = "signal\tvariant\tsample\tdosage\nA\tlead\ta\t0\nA\tlead\tb\t1\nA\tlead\tc\t2\n";

    private String file(String data) throws Exception {
        return Files.writeString(Files.createTempFile(tmp, "pics", ".tsv"), data).toString();
    }

    private Path run(int expected, String... args) throws Exception {
        Path dir = Files.createTempDirectory(tmp, "run").resolve("result");
        var cmd = new ArrayList<>(List.of("finemap", "--out", dir.toString()));
        cmd.addAll(List.of(args));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(expected, PicsCli.run(cmd.toArray(String[]::new), stream, stream), log::toString);
        }
        if (expected != 0) {
            String message = expected == 2 ? "FAIL2" : "SKIP3";
            assertTrue(log.toString().contains(message), log::toString);
            assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains(message));
            for (String name : List.of("results", "signals", "excluded", "overlap", "shared"))
                assertFalse(Files.exists(dir.resolve(name + ".tsv")));
        }
        return dir;
    }

    @Test void openTargetsNormalizesBeforeTheCoverageCut() throws Exception {
        // Open Targets gentropy test_likelihoods_normalise_to_dev_posteriors.
        Path dir = run(0, "--signals", file(INFO), "--ld", file(HEAD + "A\tlead\tx\t0.8\n" + SELF),
                "--coverage", "0.90");
        var result = Files.readAllLines(dir.resolve("results.tsv"));
        String[] top = result.get(1).split("\t"), other = result.get(2).split("\t");
        assertEquals("lead", top[2]);
        assertEquals(0.9288304011311763, Double.parseDouble(top[5]), 2e-14);
        assertEquals(0.07116959886882368, Double.parseDouble(other[5]), 2e-14);
        assertEquals("true", top[8]);
        assertEquals("false", other[8]);
        assertEquals(1.0, Double.parseDouble(other[7]), 1e-14);
    }

    @Test void strictAndInclusiveRulesDifferOnlyAtTheBoundary() throws Exception {
        var ld = file(HEAD + SELF + "A\tlead\tlow\t0.499\nA\tlead\tat\t0.5\nA\tlead\thigh\t0.501\n");
        var info = file(INFO);
        Path original = run(0, "--signals", info, "--ld", ld);
        Path inclusive = run(0, "--signals", info, "--ld", ld, "--rule", "gentropy");
        assertEquals(3, Files.readAllLines(original.resolve("results.tsv")).size());
        assertEquals(4, Files.readAllLines(inclusive.resolve("results.tsv")).size());
        assertEquals("A\tat\t0.5", Files.readAllLines(original.resolve("excluded.tsv")).get(2));
        assertEquals(2, Files.readAllLines(inclusive.resolve("excluded.tsv")).size());
    }

    @Test void perfectProxiesKeepTheLeadFirstAndWarnOnSplitTies() throws Exception {
        Path dir = run(0, "--signals", file(INFO), "--ld", file(HEAD + SELF + "A\tlead\talpha\t1\n"),
                "--coverage", "0.5");
        var result = Files.readAllLines(dir.resolve("results.tsv"));
        assertEquals("lead", result.get(1).split("\t")[2]);
        assertTrue(result.get(1).endsWith("\t0.5\t1\t0.5\ttrue"));
        assertTrue(result.get(2).endsWith("\t0.5\t2\t1.0\tfalse"));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("tied variants"));
    }

    @Test void perSignalDosagesMatchByIdAcrossDifferentCohorts() throws Exception {
        String doses = DOSES + "A\tx\tc\t0\nA\tx\ta\t2\nA\tx\tb\t1\n"
                + "B\tx\tz\t0\nB\tx\ty\t0\nB\tx\tw\t1\nB\tx\tv\t1\n";
        Path dir = run(0, "--signals", file(INFO + "B\tx\t3.2\n"), "--dosages", file(doses),
                "--compare", file("set\tvariant\nCD\tlead\nCD\ty\n"));
        assertEquals("A\tCD\t2\t2\t1\t1\t0.5", Files.readAllLines(dir.resolve("overlap.tsv")).get(1));
        assertEquals("B\tCD\t1\t2\t0\t0\t0.0", Files.readAllLines(dir.resolve("overlap.tsv")).get(2));
        assertEquals("A\tCD\tlead\t0.5", Files.readAllLines(dir.resolve("shared.tsv")).get(1));
        String warnings = Files.readString(dir.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("3 external set entries"));
        assertTrue(warnings.contains("only the lead"));
        assertEquals("3", Files.readAllLines(dir.resolve("signals.tsv")).get(1).split("\t")[3]);
        assertEquals("4", Files.readAllLines(dir.resolve("signals.tsv")).get(2).split("\t")[3]);
    }

    @Test void rejectsConflictingOrIncompletePanelsWithoutPartialResults() throws Exception {
        String info = file(INFO);
        for (String body : List.of("A\tlead\tx\t1\n", SELF + SELF, "A\tother\tlead\t1\n",
                SELF + "A\tlead\tbad\t-0.7\n", SELF + "A\tlead\tbad\t1.01\n", SELF + "A\tlead\tx\tNaN\n",
                SELF + "C\tlead\ty\t1\n", "A\tlead\tlead\t0.99\n"))
            run(2, "--signals", info, "--ld", file(HEAD + body));
        String ld = file(HEAD + SELF);
        run(2, "--signals", file(INFO + "B\tnext\t4\n"), "--ld", ld);
        run(2, "--signals", file(INFO + "A\tnext\t4\n"), "--ld", ld);
        run(2, "--signals", file(INFO.replace("10", "-2")), "--ld", ld);
        run(2, "--signals", info, "--ld", ld, "--dosages", file(DOSES));
        run(2, "--signals", info, "--ld", ld, "--coverage", "1");
        run(2, "--signals", info, "--ld", ld, "--compare", file("set\tvariant\nX\tv\nX\tv\n"));
        run(3, "--signals", info, "--ld", tmp.resolve("missing.tsv").toString());
    }

    @Test void malformedDosagesRequireCorrection() throws Exception {
        String info = file(INFO);
        for (String body : List.of("A\tlead\ta\t1\n", "A\tx\ta\t1\n", "A\tx\ta\t2.3\n",
                "A\tx\ta\t1\nA\tx\tb\t1\nA\tx\tc\t1\n", "A\tx\ta\t1\nA\tx\tb\t0\nA\tx\td\t2\n"))
            run(2, "--signals", info, "--dosages", file(DOSES + body));
        run(2, "--signals", info, "--dosages", file(DOSES.replace("lead", "other")));
    }

    @Test void largeScoresAndNearPerfectLdAreFinite() throws Exception {
        var result = PicsModel.fit("lead", 5_000, Map.of("lead", 1.0, "x", 0.51, "y", Math.nextDown(1.0)),
                false, 0.95);
        assertEquals(1, result.underflows());
        assertEquals(2, result.credible().size());
        assertTrue(result.members().get(1).posterior() > 0.499);
        assertEquals(1.0, result.mass(), 1e-14);
    }
}
