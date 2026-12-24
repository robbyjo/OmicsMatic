/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.jlinalg.stats.SeuratModuleScore;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class SeuratCycleCliTest {
    @TempDir Path dir;
    private static final String HEADER = "module\tgene\n";
    private static final String S = "S\tg11\nS\tg3\nS\tg7\n";
    private static final String G2M = "G2M\tg5\nG2M\tg9\nG2M\tg1\n";
    private static final List<String> CELLS = List.of("z", "x", "y", "tie", "zero", "trend");

    private static double[][] data() {
        double[][] matrix = new double[12][CELLS.size()];
        for (int i = 0; i < matrix.length; i++) {
            boolean s = i % 4 == 3;
            boolean g2m = i % 4 == 1;
            matrix[i] = new double[]{s ? 1 : 0, g2m ? 1 : 0, s || g2m ? 0 : 1,
                    s || g2m ? 1 : 0, 0, 10 * i};
        }
        return matrix;
    }

    private static String matrix() {
        StringBuilder t = new StringBuilder("gene\t").append(String.join("\t", CELLS)).append('\n');
        double[][] x = data();
        for (int i = 0; i < x.length; i++) {
            t.append('g').append(i);
            for (double v : x[i]) t.append('\t').append(v);
            t.append('\n');
        }
        return t.toString();
    }

    private void gzip(String name, String body) throws IOException {
        if (body == null) return;
        try (var stream = new GZIPOutputStream(Files.newOutputStream(dir.resolve(name)))) {
            stream.write(body.getBytes(StandardCharsets.UTF_8));
        }
    }

    private Path run(String destination, int code, String expression, String modules, String... options)
            throws IOException {
        Path output = dir.resolve(destination);
        boolean existing = Files.exists(output);
        gzip("data.tsv.gz", expression);
        gzip("sets.tsv.gz", modules);
        var args = new ArrayList<>(List.of("cycle", "--expression", dir.resolve("data.tsv.gz").toString(),
                "--modules", dir.resolve("sets.tsv.gz").toString(), "--nbin", "3", "--out", output.toString()));
        args.addAll(List.of(options));
        var messages = new ByteArrayOutputStream();
        try (var log = new PrintStream(messages, true, StandardCharsets.UTF_8)) {
            assertEquals(code, SeuratModuleCli.run(args.toArray(String[]::new), log, log),
                    messages.toString(StandardCharsets.UTF_8));
        }
        if (!existing) {
            assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
            if (code != 0) {
                String status = code == 3 ? "SKIP3" : "FAIL2";
                assertTrue(messages.toString(StandardCharsets.UTF_8).contains(status));
                assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(status));
                for (String file : List.of("scores.tsv", "features.tsv", "controls.tsv", "bins.tsv", "work"))
                    assertFalse(Files.exists(output.resolve(file)), file);
            }
        }
        return output;
    }

    @Test void scoresOrderedCellsAndDistinguishesNegativeAndNonnegativeTies() throws IOException {
        // Four controls exhaust each bin. Both phases draw the full background.
        Path out = run("out", 0, matrix(), HEADER + G2M + S, "--ctrl", "4");
        double[][] expected = SeuratModuleScore.score(data(), new int[][]{{11, 3, 7}, {5, 9, 1}}, 3, 4, 1).scores();
        List<String> lines = Files.readAllLines(out.resolve("scores.tsv"));
        assertEquals("cell\tS.Score\tG2M.Score\tPhase\tCC.Difference", lines.get(0));
        assertEquals(CELLS.size() + 1, lines.size());
        List<String> phases = List.of("S", "G2M", "G1", "Undecided", "Undecided");
        for (int i = 0; i < CELLS.size(); i++) {
            String[] row = lines.get(i + 1).split("\t", -1);
            assertEquals(5, row.length);
            assertEquals(CELLS.get(i), row[0]);
            assertEquals(expected[0][i], Double.parseDouble(row[1]));
            assertEquals(expected[1][i], Double.parseDouble(row[2]));
            if (i < phases.size()) assertEquals(phases.get(i), row[3]);
            assertEquals(expected[0][i] - expected[1][i], Double.parseDouble(row[4]));
        }
    }

    @Test void matchesControlDrawsBeforeFilteringAndAlwaysOrdersSFirst() throws IOException {
        String shorter = "S\tg11\nS\tabsent\nS\tg3\n";
        String longer = G2M + "G2M\tmissing\n";
        Path auto = run("auto", 0, matrix(), HEADER + longer + shorter, "--seed", "73");
        Path explicit = run("explicit", 0, matrix(), HEADER + shorter + longer, "--ctrl", "3", "--seed", "73");
        for (String f : List.of("scores.tsv", "controls.tsv"))
            assertEquals(Files.readString(explicit.resolve(f)), Files.readString(auto.resolve(f)));
        assertTrue(Files.readString(auto.resolve("manifest.yaml")).contains("ctrl: 3"));
        assertTrue(Files.readString(auto.resolve("WARNINGS.md")).contains("WARNING"));
        List<String> coverage = Files.readAllLines(auto.resolve("features.tsv"));
        assertEquals("module\tgene\tpresent", coverage.get(0));
        assertEquals(8, coverage.size());
        assertTrue(coverage.containsAll(List.of("S\tabsent\tfalse", "S\tg11\ttrue", "G2M\tmissing\tfalse")));
        int[][] draws = SeuratModuleScore.score(data(), new int[][]{{11, 3}, {5, 9, 1}}, 3, 3, 73).controls();
        var expected = new ArrayList<String>();
        for (int i : draws[0]) expected.add("S\tg" + i);
        for (int i : draws[1]) expected.add("G2M\tg" + i);
        assertEquals(expected, Files.readAllLines(auto.resolve("controls.tsv")).stream().skip(1).map(line -> {
            String[] fields = line.split("\t");
            return fields[0] + "\t" + fields[2];
        }).toList());
    }

    @ParameterizedTest
    @ValueSource(strings = {S, G2M, S + G2M + "G1\tg8\n", S + G2M + "S\tg3\n",
            "S\tg1\nS\tunknown\n" + G2M, S + "G2M\tg2\n", S + "g2m\tg2\ng2m\tg7\n"})
    void rejectsInvalidSignaturesWithoutPublishingScores(String sets) throws IOException {
        run("out", 2, matrix(), HEADER + sets);
    }

    @Test void withholdsScoresIfBinHasTooFewGenes() throws IOException {
        run("out", 2, matrix(), HEADER + S + G2M, "--ctrl", "5");
    }

    @Test void missingExpressionSkips() throws IOException {
        run("out", 3, null, HEADER + S + G2M);
    }

    @Test void missingModulesSkip() throws IOException {
        run("out", 3, matrix(), null);
    }

    @Test void rejectsPaddedGeneInSignature() throws IOException {
        run("out", 2, matrix(), HEADER + S.replace("g11", " g11") + G2M);
    }

    @Test void rejectsPaddedMatrixGene() throws IOException {
        run("out", 2, matrix().replace("g11", "g11 "), HEADER + S + G2M);
    }

    @Test void rejectsPaddedCellIdentifier() throws IOException {
        run("out", 2, matrix().replace("trend", " trend"), HEADER + S + G2M);
    }

    @Test void protectsAnExistingResult() throws IOException {
        Path out = Files.createDirectory(dir.resolve("out"));
        Path scores = Files.writeString(out.resolve("scores.tsv"), "preserve\n");
        run("out", 2, matrix(), HEADER + S + G2M);
        assertEquals("preserve\n", Files.readString(scores));
        assertFalse(Files.exists(out.resolve("analysis-status.json")));
    }
}
