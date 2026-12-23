/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.PlinkGlmInputsTest.*;

class PlinkStrataTest {
    @TempDir Path root;
    private int call(int expected, String... args) {
        var data = new ByteArrayOutputStream();
        var log = new PrintStream(data);
        int status = PlinkToolsCli.run(args, log, log);
        assertEquals(expected, status, data::toString);
        if (expected != 0) assertTrue(data.toString().contains(expected == 2 ? "FAIL2" : "SKIP3"));
        return status;
    }

    private Path scan(Fixture input, String name, String model, String coding, int expected, String... more)
            throws Exception {
        Path out = root.resolve(name);
        var args = new ArrayList<>(List.of("--task", "glm", "--engine", "native",
                "--bfile", input.prefix().toString(), "--cohort", input.cohort().toString(),
                "--genome-build", "GRCh38", "--missing", "exclude", "--model", model,
                "--covariates", "AGE,SEX", "--out", out.toString()));
        if (coding != null) args.addAll(List.of("--binary-coding", coding));
        args.addAll(List.of(more));
        call(expected, args.toArray(String[]::new));
        if (expected != 0) {
            assertFalse(Files.exists(out.resolve("results.tsv")));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(expected == 2 ? "FAIL2" : "SKIP3"));
        }
        return out;
    }

    private void archived(String model) throws Exception {
        String coding = model.equals("linear") ? null : "1/2";
        var f = fixture(root.resolve("src"), model, coding, false);
        var out = scan(f, "run", model, coding, 0);
        var rows = Files.readAllLines(out.resolve("results.tsv"));
        String[] reference = resource("plink2-" + model + ".tsv.gz").split("\n");
        assertEquals(97, rows.size());
        assertEquals(rows.size(), reference.length);
        int flipped = 0;
        for (int i = 1; i < rows.size(); i++) {
            String[] a = rows.get(i).split("\t"), b = reference[i].strip().split("\t");
            assertEquals(b[2], a[4]);
            assertEquals(b[10], a[7]);
            int sign = a[5].equals(b[6]) ? 1 : -1;
            if (sign < 0) {
                assertEquals(a[6], b[6]);
                flipped++;
            }
            double effect = Double.parseDouble(b[11]);
            if (coding != null) effect = Math.log(effect);
            assertEquals(sign * effect, Double.parseDouble(a[12]), 1e-5);
            assertEquals(Double.parseDouble(b[12]), Double.parseDouble(a[13]), 1e-5);
            assertEquals(sign * Double.parseDouble(b[13]), Double.parseDouble(a[14]), 1e-5);
            assertEquals(Double.parseDouble(b[14]), Double.parseDouble(a[16]), 1e-6);
        }
        assertEquals(40, flipped);
    }

    @Test void linearAgreesAfterAlleleAlignment() throws Exception { archived("linear"); }
    @Test void logisticAgreesAfterAlleleAlignment() throws Exception { archived("logistic"); }

    @Test void fallbackIsExplicitAndCodingInvariant() throws Exception {
        var a = fixture(root.resolve("a"), "logistic", "0/1", true);
        var b = fixture(root.resolve("b"), "logistic", "1/2", true);
        var failed = scan(a, "mle", "logistic", "0/1", 0);
        assertTrue(Files.readString(failed.resolve("issues.tsv")).contains("rs10000"));
        assertFalse(Files.readString(failed.resolve("results.tsv")).contains("rs10000"));
        var p = scan(a, "a0", "firth-fallback", "0/1", 0);
        var q = scan(b, "b1", "firth-fallback", "1/2", 0);
        assertEquals(-1, Files.mismatch(p.resolve("results.tsv"), q.resolve("results.tsv")));
        String s = Files.readString(p.resolve("results.tsv"));
        assertTrue(s.contains("\tfirth-fallback\t"));
        assertTrue(s.contains("\tlogistic\t"));
        assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("Firth"));
    }

    @Test void panelsUseTheirOwnMasksAndExactUnorderedPairs() throws Exception {
        var f = fixture(root.resolve("a"), "linear", null, false);
        var src = Files.readAllLines(f.cohort());
        List<String> rows = new ArrayList<>();
        rows.add("fid\tiid\tphenotype\tgroup\tAGE\tSEX\tbmi");
        for (int i = 1; i < src.size(); i++) {
            String[] a = src.get(i).split("\t");
            rows.add(1, String.join("\t", a[0], a[1], a[2], i <= 64 ? "X" : "Y",
                    a[3], a[4], i == 1 ? "NA" : Integer.toString(18 + i%17)));
        }
        Files.write(f.cohort(), rows);
        var out = scan(f, "run", "linear", null, 0, "--stratify", "group", "--adjust-quadratic", "bmi");
        var counts = Files.readAllLines(out.resolve("panels.tsv"));
        assertEquals(List.of("X\tbase\t2\t64\t64\t0", "X\tquadratic\t4\t64\t63\t1",
                "Y\tbase\t2\t64\t64\t0", "Y\tquadratic\t4\t64\t64\t0"), counts.subList(1, 5));
        assertEquals(385, Files.readAllLines(out.resolve("results.tsv")).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("panels.tsv"));
    }

    @Test void rankAndClassFailuresPublishNoEstimates() throws Exception {
        var f = fixture(root.resolve("a"), "linear", null, false);
        var rows = Files.readAllLines(f.cohort());
        for (int i = 1; i < rows.size(); i++) {
            var a = rows.get(i).split("\t");
            rows.set(i, String.join("\t", a[0], a[1], "1", a[3], a[3]));
        }
        Files.write(f.cohort(), rows);
        scan(f, "constant", "firth", "1/2", 2);
        scan(f, "dependent", "linear", null, 2);
    }

    @Test void invalidCodesLimitsAndMissingFiles() throws Exception {
        var a = fixture(root.resolve("a"), "logistic", "0/1", false);
        scan(a, "bad", "logistic", "1/2", 2);
        scan(a, "limit", "linear", null, 2, "--maximum-cells", "10");
        scan(a, "duplicate", "linear", null, 2, "--adjust-quadratic", "age");
        Files.delete(a.cohort());
        scan(a, "missing", "linear", null, 3);
    }

    @Test void separatedTwoGroupFitHasClosedFormPenalizedWaldVariance() throws Exception {
        Path prefix = root.resolve("dosage"), input = root.resolve("phenotype.tsv");
        StringBuilder fam = new StringBuilder(), table = new StringBuilder("fid\tiid\tphenotype\n");
        for (int i = 1; i <= 40; i++) {
            fam.append("F ").append(i).append(" 0 0 0 -9\n");
            table.append("F\t").append(i).append(i <= 8 || i > 20 ? "\t1\n" : "\t0\n");
        }
        Files.writeString(Path.of(prefix + ".fam"), fam);
        Files.writeString(Path.of(prefix + ".bim"), "1 sep 0 101 A G\n");
        Files.write(Path.of(prefix + ".bed"), new byte[]{108, 27, 1, -1, -1, -1, -1, -1, -86, -86, -86, -86, -86});
        Files.writeString(input, table);
        Path out = root.resolve("fit");
        call(0, "--task", "glm", "--engine", "native", "--model", "firth-fallback", "--binary-coding", "0/1",
                "--genome-build", "GRCh38", "--covariates", "none", "--missing", "error", "--out", out.toString(),
                "--bfile", prefix.toString(), "--cohort", input.toString());
        String[] row = Files.readAllLines(out.resolve("results.tsv")).get(1).split("\t");
        assertEquals("firth-fallback", row[11]);
        assertEquals(Math.log((20.5/.5)/(8.5/12.5)), Double.parseDouble(row[12]), 1e-8);
        assertEquals(Math.sqrt(1/20.5 + 1/.5 + 1/8.5 + 1/12.5), Double.parseDouble(row[13]), 1e-8);
    }

    @Test void recipeCanBeOverriddenAndIsHashed() throws Exception {
        var a = fixture(root.resolve("a"), "linear", null, false);
        Path recipe = root.resolve("recipe.json");
        Files.writeString(recipe, "{\"task\":\"glm\",\"engine\":\"native\",\"model\":\"logistic\","
                + "\"covariates\":\"AGE,SEX\",\"missing\":\"error\",\"genome-build\":\"GRCh37\"}");
        var out = root.resolve("fit");
        call(0, "--options-file", recipe.toString(), "--bfile", a.prefix().toString(),
                "--cohort", a.cohort().toString(), "--model", "linear", "--out", out.toString());
        String manifest = Files.readString(out.resolve("manifest.yaml"));
        assertTrue(manifest.contains(FollowupSupport.hash(recipe)));
        assertTrue(manifest.contains("linear"));
        call(0, "--task", "glm", "--help");
    }
}
