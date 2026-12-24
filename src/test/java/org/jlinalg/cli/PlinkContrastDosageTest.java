/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

final class PlinkContrastDosageTest {
    @TempDir Path dir;

    @Test void psamWithoutFamilyUsesZeroAndPreservesStructuralExclusions() throws Exception {
        Path psam = Files.writeString(dir.resolve("axis.psam"), "#IID SEX\nA 2\nB 1\nC 1\nD 2\nE 2\nF 2\nG 1\nH 1\n");
        Path cohort = Files.writeString(dir.resolve("c.tsv"), """
                fid\tiid\ty1\ty2\tPC1
                0\tH\t.\t.\tNA
                0\tD\t2\t.\t4
                0\tC\t2\t2\t3
                0\tE\tNA\t2\t5
                0\tG\t1\t1\tNA
                0\tA\t1\t1\t1
                0\tF\t.\t2\t6
                0\tB\t1\t1\t2
                """);
        var axis = PlinkDosageCohort.axis(psam);
        var rows = PlinkContrasts.read(cohort, axis, List.of("y1", "y2"), List.of("PC1"), "1/2", "exclude");
        var p = PlinkContrasts.panel("y1", rows.get("y1"), 1, false);
        var info = PlinkDosageCohort.writePanel(dir, axis, p, rows.get("y1"));
        assertEquals(new PlinkDosageCohort.Info(8, 4, 2, List.of("C1")), info);
        assertEquals(List.of("#FID\tIID\tTRAIT", "0\tA\t1", "0\tB\t1", "0\tC\t2", "0\tD\t2"),
                Files.readAllLines(dir.resolve("phenotype.tsv")));
        assertEquals(List.of("#FID\tIID", "0\tA", "0\tB", "0\tC", "0\tD"), Files.readAllLines(dir.resolve("keep.tsv")));
        var ledger = Files.readAllLines(dir.resolve("sample-ledger.tsv"));
        assertEquals("5\t0\tE\tMISSING_TRAIT\t.", ledger.get(5));
        assertEquals("6\t0\tF\tOUTSIDE_CONTRAST\t.", ledger.get(6));
        assertEquals("7\t0\tG\tMISSING_COVARIATE\tC1", ledger.get(7));
        assertEquals("8\t0\tH\tOUTSIDE_CONTRAST\t.", ledger.get(8));
        assertThrows(IOException.class, () -> PlinkContrasts.read(cohort, axis, List.of("y1","y2"),
                List.of("PC1"), "1/2", "error"));
    }

    @Test void neverAssumeTwoRowsWithSameIidReferToOnePerson() throws Exception {
        var file = Files.writeString(dir.resolve("ident.psam"), "#FID IID\nF A\nG A\n");
        var axis = PlinkDosageCohort.axis(file);
        var cohort = Files.writeString(dir.resolve("ids.tsv"), "fid\tiid\tx\ty\nG\tA\t1\t.\nF\tA\t0\t0\n");
        var rows = PlinkContrasts.read(cohort, axis, List.of("x","y"), List.of(), "0/1", "error");
        assertEquals(0, rows.get("x").get(0).y());
        assertEquals(1, rows.get("x").get(1).y());
        var p = PlinkContrasts.panel("y", rows.get("y"), 0, false);
        assertThrows(IOException.class, () -> PlinkDosageCohort.writePanel(dir, axis, p, rows.get("y")));
        assertFalse(Files.exists(dir.resolve("keep.tsv")));
        Files.writeString(file, "#FID IID\nF A\nF A\n");
        assertThrows(IOException.class, () -> PlinkDosageCohort.axis(file));
    }

    private void reject(String suffix, int expected, String model, String... extra) throws Exception {
        var target = dir.resolve(suffix);
        var args = new java.util.ArrayList<>(List.of("--task","dosage","--operation","glm","--model",model,
                "--binary-coding","0/1","--covariates","none","--pfile","panel","--cohort","cohort.tsv",
                "--out",target.toString(),"--home",dir.resolve("absent").toString()));
        args.addAll(List.of(extra));
        var text = new ByteArrayOutputStream();
        try (var stream = new PrintStream(text)) {
            assertEquals(expected, PlinkToolsCli.run(args.toArray(String[]::new), stream, stream), text::toString);
        }
        assertTrue(Files.readString(target.resolve("WARNINGS.md")).contains(expected == 3 ? "SKIP3" : "FAIL2"));
        for (String f : List.of("work","results.tsv","overlap.tsv","membership.tsv","contrast-1"))
            assertFalse(Files.exists(target.resolve(f)));
    }

    @Test void invalidModesDifferFromUnavailableRuntime() throws Exception {
        reject("unavailable", 3, "logistic", "--contrasts","A,B","--missing","exclude");
        reject("quantitative", 2, "linear", "--contrasts","A,B","--missing","exclude");
        reject("incomplete", 2, "logistic", "--contrasts","A,B");
        reject("ignored", 2, "logistic", "--missing","error");
        reject("profile", 2, "firth-fallback", "--contrasts","A,B","--missing","exclude","--profile","p107");
    }

    @Test void nearIntegersDoNotBecomeBinaryOutcomesByRounding() throws Exception {
        var ids = List.of(new PlinkGlmInputs.Id("F","A"));
        for (String coding : List.of("1/2", "0/1")) {
            for (String token : List.of("1.00000000000000001", "0.99999999999999999")) {
                Path cohort = Files.writeString(dir.resolve("codes.tsv"), "fid\tiid\ta\tb\nF\tA\t" + token + "\t.\n");
                assertThrows(IOException.class, () -> PlinkContrasts.read(cohort, ids,
                        List.of("a","b"), List.of(), coding, "exclude"));
            }
        }
    }
}
