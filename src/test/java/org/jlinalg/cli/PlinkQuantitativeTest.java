/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class PlinkQuantitativeTest {
    @TempDir Path root;
    private Path run(int code, String name, String model, String transform, String cov, Path traits, String... extra)
            throws Exception {
        Path out = root.resolve(name);
        var args = new ArrayList<>(List.of("--task", "quantitative", "--engine", "native", "--model", model,
                "--transform", transform, "--missing", "exclude", "--covariates", cov, "--cohort",
                traits.toString(), "--out", out.toString()));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        var stream = new PrintStream(bytes);
        assertEquals(code, PlinkToolsCli.run(args.toArray(String[]::new), stream, stream), bytes::toString);
        if (code != 0) {
            assertTrue(bytes.toString().contains(code == 3 ? "SKIP3" : "FAIL2"));
            assertTrue(Files.exists(out.resolve("WARNINGS.md")));
            for (var file : List.of("covariates.tsv", "results.tsv", "transformed.tsv"))
                assertFalse(Files.exists(out.resolve(file)));
        }
        return out;
    }

    private Path table(String content) throws IOException {
        return Files.writeString(root.resolve("pheno"), content);
    }

    @Test void noSnpDoesNotRequireGenotypesAndUsesTraitSpecificRows() throws Exception {
        Path t = table("fid\tiid\tx\ty\tz\nA\t1\t1\t2\tNA\nA\t2\t2\t3\t3\nB\t1\t3\t5\t1\nB\t2\t4\t4\t4\n");
        var out = run(0, "out", "no-snp", "none", "x", t);
        var effects = Files.readAllLines(out.resolve("covariates.tsv"));
        assertEquals(3, effects.size());
        String[] row = effects.get(1).split("\t");
        assertEquals("4", row[3]);
        assertEquals("2", row[4]);
        assertEquals(.8, Double.parseDouble(row[5]), 1e-12);
        assertEquals(Math.sqrt(.18), Double.parseDouble(row[6]), 1e-12);
        assertEquals("3", effects.get(2).split("\t")[3]);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("sample-trait"));
    }

    @Test void rankingUsesAverageTiesExcludesNAAndMakesConventionExplicit() throws Exception {
        Path t = table("fid\tiid\tvalue\nA\t1\t1\nA\t2\t1\nA\t3\tNA\nA\t4\t3\nA\t5\t4\n");
        for (String method : List.of("midpoint", "blom")) {
            var dir = run(0, method, "prepare", "residual-int", "none", t, "--rank-method", method);
            var lines = Files.readAllLines(dir.resolve("transformed.tsv"));
            assertEquals("A\t3\tNA", lines.get(3));
            assertEquals(lines.get(1).split("\t")[2], lines.get(2).split("\t")[2]);
            double q = method.equals("midpoint") ? .25 : 1.125/4.25;
            assertEquals(jdistlib.Normal.quantile(q,0,1,true,false), Double.parseDouble(lines.get(1).split("\t")[2]),1e-12);
        }
        run(2, "unstated", "prepare", "residual-int", "none", t);
    }

    @Test void failedTraitsDoNotLeakPartialFits() throws Exception {
        Path t = table("fid\tiid\tx\tgood\tflat\nA\t1\t1\t1\t3\nA\t2\t2\t2\t3\nA\t3\t3\t4\t3\nA\t4\t4\t2\t3\n");
        var out = run(0, "out", "prepare", "log-residual-int", "x", t, "--rank-method", "blom");
        assertTrue(Files.readString(out.resolve("issues.tsv")).contains("flat"));
        assertFalse(Files.readString(out.resolve("covariates.tsv")).contains("flat"));
        assertEquals(4, Files.readAllLines(out.resolve("transformed.tsv")).stream().filter(s -> s.endsWith("\tNA")).count());
    }

    @Test void nonpositiveLogDuplicateIdsAndAbsentInputsFailClearly() throws Exception {
        Path t = table("fid\tiid\tv\nA\t1\t0\nA\t2\t1\nA\t3\t4\n");
        run(2, "badlog", "prepare", "log-residual-int", "none", t, "--rank-method", "blom");
        table("fid\tiid\tv\nA\t1\t1\nA\t1\t2\nA\t3\t4\n");
        run(2, "duplicate", "prepare", "residual-int", "none", t, "--rank-method", "blom");
        run(3, "absent", "no-snp", "none", "age", root.resolve("absent.tsv"));
    }

    @Test void rankDeficientAndZeroVarianceFitsFail() throws Exception {
        Path t = table("fid\tiid\tx\tz\ty\nF\t1\t1\t2\t3\nF\t2\t2\t4\t3\nF\t3\t3\t6\t5\nF\t4\t4\t8\t1\n");
        run(2, "rank", "no-snp", "none", "x,z", t);
        table("fid\tiid\tx\ty\nF\t1\t1\t2\nF\t2\t2\t4\nF\t3\t3\t6\n");
        run(2, "perfect", "no-snp", "none", "x", t);
    }

    private PlinkGlmInputsTest.Fixture fixture() throws Exception {
        var f = PlinkGlmInputsTest.fixture(root.resolve("input"), "linear", null, false);
        var rows = new ArrayList<String>();
        rows.add("fid\tiid\tAGE\tSEX\tlevel");
        for (String line : Files.readAllLines(f.cohort()).subList(1, 129)) {
            var a = line.split("\t");
            rows.add(1, String.join("\t", a[0], a[1], a[3], a[4], a[2]));
        }
        Files.write(f.cohort(), rows);
        return f;
    }

    @Test void fullScanMatchesArchivedAdditiveFitAndJointConditioningRemovesTestedMarker() throws Exception {
        var f = fixture();
        var out = run(0, "out", "scan", "none", "AGE,SEX", f.cohort(), "--bfile", f.prefix().toString(),
                "--genome-build", "GRCh37");
        var results = Files.readAllLines(out.resolve("results.tsv"));
        assertEquals(97, results.size());
        var row = results.get(1).split("\t");
        assertEquals("rs10000", row[4]);
        assertEquals(.0727059, Double.parseDouble(row[12]), 1e-6);
        String ids = Files.writeString(root.resolve("ids"), "rs10001\nrs10000\n").toString();
        var fixed = run(0, "fixed", "scan", "none", "AGE,SEX", f.cohort(), "--bfile", f.prefix().toString(),
                "--genome-build", "GRCh37", "--condition-list", ids);
        assertFalse(Files.readString(fixed.resolve("results.tsv")).contains("rs10000"));
        assertEquals(95, Files.readAllLines(fixed.resolve("results.tsv")).size());
        assertEquals("1\t1\trs10001", Files.readAllLines(fixed.resolve("conditions.tsv")).get(1));
        var joint = run(0, "joint", "no-snp", "none", "AGE,SEX", f.cohort(), "--bfile", f.prefix().toString(),
                "--genome-build", "GRCh37", "--condition-list", ids);
        assertEquals(5, Files.readAllLines(joint.resolve("covariates.tsv")).size());
    }

    @Test void thresholdStopAndTruncationAreDistinct() throws Exception {
        var f = fixture();
        for (String threshold : List.of("1", "1e-200")) {
            var out = run(0, threshold, "stepwise", "none", "AGE,SEX", f.cohort(), "--bfile", f.prefix().toString(),
                    "--genome-build", "GRCh37", "--initial-p", threshold, "--conditional-p", "1", "--max-steps", "1");
            var rounds = Files.readAllLines(out.resolve("rounds.tsv"));
            if (threshold.equals("1")) {
                assertEquals(3, rounds.size());
                assertTrue(rounds.get(1).endsWith("\tADD"));
                assertTrue(rounds.get(2).endsWith("\tSTEP_LIMIT"));
                assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("incomplete"));
                assertTrue(Files.readString(out.resolve("conditions.tsv")).contains(rounds.get(1).split("\t")[6]));
            } else {
                assertEquals(2, rounds.size());
                assertTrue(rounds.get(1).endsWith("\tSTOP_THRESHOLD"));
            }
        }
    }

    @Test void missingConditionsAndExtraneousOptionsAreRejected() throws Exception {
        var f = fixture();
        String ids = Files.writeString(root.resolve("ids"), "unknown\n").toString();
        run(2, "unknown", "scan", "none", "AGE,SEX", f.cohort(), "--bfile", f.prefix().toString(),
                "--genome-build", "GRCh37", "--condition-list", ids);
        run(2, "wrong", "no-snp", "none", "AGE,SEX", f.cohort(), "--initial-p", "1");
        run(2, "missing", "stepwise", "none", "AGE,SEX", f.cohort(), "--bfile", f.prefix().toString(),
                "--genome-build", "GRCh37");
    }
}
