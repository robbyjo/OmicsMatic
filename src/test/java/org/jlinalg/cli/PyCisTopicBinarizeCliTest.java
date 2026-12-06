/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.jlinalg.singlecell.TopicBinarization;
import org.jlinalg.singlecell.TopicBinarization.Method;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PyCisTopicBinarizeCliTest {
    @TempDir Path dir;

    @Test void scoresWeightTopicSpecificityAcrossFeatures() {
        double[] row = {.2, .8};
        TopicBinarization.smooth(row);
        assertArrayEquals(new double[]{-.2 * Math.log(2), .8 * Math.log(2)}, row, 1e-14);
    }

    @Test void originalDataOrderSurvivesHistogramSelection() {
        double[] p = {1, 0, .04, .01, .95, .99};
        for (Method method : List.of(Method.OTSU, Method.YEN))
            assertArrayEquals(new int[]{0, 4, 5}, TopicBinarization.select(p, method, 10, 2).members());
        assertArrayEquals(new int[]{0, 5}, TopicBinarization.select(p, Method.NTOP, 10, 2).members());
    }

    @Test void cliWritesFeatureNamesAndInputUnitsAndProtectsExistingResults() throws Exception {
        Path matrix = dir.resolve("matrix.tsv"), out = dir.resolve("out");
        Files.writeString(matrix, "region\tA\tB\nchr1:1-3\t.01\t.90\nchr1:3-6\t.02\t.75\nchr1:6-9\t.90\t.01\nchr1:9-12\t.75\t.02\n");
        String[] args = {"binarize","--matrix",matrix.toString(),"--method","ntop","--ntop","2",
                         "--smooth","false","--out",out.toString()};
        try (var messages = new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(0, PyCisTopicBinarizeCli.run(args, messages, messages));
            var lines = Files.readAllLines(out.resolve("results/members.tsv"));
            assertTrue(lines.contains("A\tchr1:6-9\t0.9"));
            assertTrue(lines.contains("B\tchr1:1-3\t0.9"));
            assertEquals(5, lines.size());
            assertEquals(2, PyCisTopicBinarizeCli.run(args, messages, messages));
            assertEquals(lines, Files.readAllLines(out.resolve("results/members.tsv")));
        }
    }

    @Test void missingAndMalformedMatricesPublishActionableWarnings() throws Exception {
        Path matrix = dir.resolve("matrix.tsv");
        try (var messages = new PrintStream(new ByteArrayOutputStream())) {
            for (int i = 0; i < 2; i++) {
                Path out = dir.resolve("out" + i);
                if (i == 1) Files.writeString(matrix, "region\tT\na\t.1\na\t.3\n");
                assertEquals(i == 0 ? 3 : 2, PyCisTopicBinarizeCli.run(
                        new String[]{"binarize","--matrix",matrix.toString(),"--out",out.toString()}, messages, messages));
                assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(i == 0 ? "SKIP3" : "FAIL2"));
                assertFalse(Files.exists(out.resolve("results")));
            }
        }
    }
}
