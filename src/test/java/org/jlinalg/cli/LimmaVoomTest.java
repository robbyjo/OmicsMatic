/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class LimmaVoomTest {
    @TempDir Path dir;
    private static final int GENES = 48, N = 8;
    private static final String[] SAMPLES = {"S1", "S2", "S3", "S4", "S5", "S6", "S7", "S8"};
    private static final String INTERCEPT = "(Intercept)";
    private static final List<String> TABLES = List.of("logcpm.tsv", "weights.tsv", "residuals.tsv",
            "adjusted.tsv", "coefficients.tsv", "libraries.tsv", "trend.tsv");
    private final double[][] values = new double[GENES][N];
    private Path counts, design, sizes;
    private int sequence;

    @BeforeEach void prepare() throws IOException {
        counts = dir.resolve("feature counts.tsv");
        design = dir.resolve("design.tsv");
        sizes = dir.resolve("sizes.tsv");
        var x = new StringBuilder("sample\t(Intercept)\tcase\tbatch\n");
        for (int i = 0; i < N; i++) {
            x.append(SAMPLES[i]).append("\t1\t").append(i % 2).append('\t').append(i / 2 % 2).append('\n');
            for (int g = 0; g < GENES; g++) {
                int jitter = (g * 13 + i * i * 5 + g * i) % 23;
                values[g][i] = 3 + g * (i + 4) + jitter + (i % 2) * (g % 7) + (i / 2 % 2) * 19;
            }
        }
        values[0][0] = 0;
        values[1][1] += .25;
        Files.writeString(design, x);
        writeCounts();
    }

    private double[] writeCounts() throws IOException {
        var table = new StringBuilder("feature\t" + String.join("\t", SAMPLES) + "\n");
        double[] totals = new double[N];
        for (int g = 0; g < GENES; g++) {
            table.append("gene").append(g);
            for (int i = 0; i < N; i++) {
                table.append('\t').append(values[g][i]);
                totals[i] += values[g][i];
            }
            table.append('\n');
        }
        Files.writeString(counts, table);
        return totals;
    }

    private void writeSizes(double[] libraries) throws IOException {
        var table = new StringBuilder("sample\tlibrary_size\n");
        for (int i = 0; i < libraries.length; i++)
            table.append(SAMPLES[i]).append('\t').append(libraries[i]).append('\n');
        Files.writeString(sizes, table);
    }

    private Path run(int expected, String... extra) throws IOException {
        Path out = dir.resolve("analysis " + (++sequence));
        var args = new ArrayList<>(List.of("voom", "--counts", counts.toString(), "--out", out.toString()));
        args.addAll(List.of(extra));
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages, true, UTF_8)) {
            int code = LimmaWorkflowCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, messages.toString(UTF_8));
        }
        for (String file : TABLES) assertEquals(expected == 0, Files.isRegularFile(out.resolve(file)), file);
        if (expected == 0 || Files.exists(out)) {
            assertTrue(Files.isRegularFile(out.resolve("manifest.yaml")));
            assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        }
        if (expected != 0) {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(messages.toString(UTF_8).contains(marker), messages.toString(UTF_8));
            if (Files.exists(out)) assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
        }
        return out;
    }

    private static double[][] matrix(Path out, String file, String... columns) throws IOException {
        double[][] result = new double[GENES][columns.length];
        try (var data = AnalysisFileSupport.open(out.resolve(file), "feature")) {
            var header = new ArrayList<>(List.of("feature"));
            header.addAll(List.of(columns));
            assertEquals(header, data.getHeaderNames(), file);
            int g = 0;
            for (var row : data) {
                assertTrue(row.isConsistent(), file);
                assertEquals("gene" + g, row.get("feature"), file);
                for (int j = 0; j < columns.length; j++) {
                    result[g][j] = Double.parseDouble(row.get(columns[j]));
                    assertTrue(Double.isFinite(result[g][j]), file);
                }
                g++;
            }
            assertEquals(GENES, g, file);
        }
        return result;
    }

    private double[][] checkLogCpm(Path out, double[] libraries) throws IOException {
        double[][] y = matrix(out, "logcpm.tsv", SAMPLES);
        for (int g = 0; g < GENES; g++) for (int i = 0; i < N; i++) {
            double expected = Math.log((values[g][i] + .5) * 1e6 / (libraries[i] + 1)) / Math.log(2);
            assertEquals(expected, y[g][i], 1e-10);
        }
        return y;
    }

    @Test void defaultInterceptIsTheWeightedMeanAndAdaptiveSpanIsTheDefault() throws IOException {
        double[] totals = writeCounts();
        Path out = run(0);
        Path adaptive = run(0, "--span", "adaptive");
        for (String file : List.of("logcpm.tsv", "weights.tsv", "residuals.tsv", "adjusted.tsv"))
            assertArrayEquals(Files.readAllBytes(out.resolve(file)), Files.readAllBytes(adaptive.resolve(file)));
        var y = checkLogCpm(out, totals);
        var w = matrix(out, "weights.tsv", SAMPLES);
        var beta = matrix(out, "coefficients.tsv", INTERCEPT);
        var residual = matrix(out, "residuals.tsv", SAMPLES);
        var adjusted = matrix(out, "adjusted.tsv", SAMPLES);
        for (int g = 0; g < GENES; g++) {
            double sum = 0, weighted = 0;
            for (int i = 0; i < N; i++) {
                assertTrue(w[g][i] > 0);
                sum += w[g][i];
                weighted += w[g][i] * y[g][i];
                assertEquals(y[g][i] - beta[g][0], residual[g][i], 1e-9);
                assertEquals(y[g][i], adjusted[g][i], 1e-9);
            }
            assertEquals(weighted / sum, beta[g][0], 1e-9);
        }
    }

    @Test void restoresOnlyNamedEffectsAndLeavesTheWeightedFitUnchanged() throws IOException {
        String file = design.toString();
        Path base = run(0, "--design", file, "--span", ".6");
        Path kept = run(0, "--design", file, "--span", ".6", "--keep", "case");
        Path all = run(0, "--design", file, "--span", ".6", "--keep", "case,batch");
        for (Path other : List.of(kept, all))
            for (String f : List.of("weights.tsv", "coefficients.tsv", "residuals.tsv"))
                assertArrayEquals(Files.readAllBytes(base.resolve(f)), Files.readAllBytes(other.resolve(f)));
        var y = matrix(base, "logcpm.tsv", SAMPLES);
        var w = matrix(base, "weights.tsv", SAMPLES);
        var beta = matrix(base, "coefficients.tsv", INTERCEPT, "case", "batch");
        var residual = matrix(base, "residuals.tsv", SAMPLES);
        var intercept = matrix(base, "adjusted.tsv", SAMPLES);
        var withCase = matrix(kept, "adjusted.tsv", SAMPLES);
        var restored = matrix(all, "adjusted.tsv", SAMPLES);
        boolean nonzeroCase = false, nonzeroBatch = false;
        for (int g = 0; g < GENES; g++) {
            double total = 0, score0 = 0, scoreCase = 0, scoreBatch = 0;
            nonzeroCase |= Math.abs(beta[g][1]) > 1e-4;
            nonzeroBatch |= Math.abs(beta[g][2]) > 1e-4;
            for (int i = 0; i < N; i++) {
                double group = i % 2, batch = i / 2 % 2;
                double expected = y[g][i] - beta[g][0] - group * beta[g][1] - batch * beta[g][2];
                assertEquals(expected, residual[g][i], 1e-9);
                assertEquals(expected + beta[g][0], intercept[g][i], 1e-9);
                assertEquals(y[g][i] - batch * beta[g][2], withCase[g][i], 1e-9);
                assertEquals(y[g][i], restored[g][i], 1e-9);
                assertTrue(w[g][i] > 0);
                total += w[g][i];
                score0 += w[g][i] * expected;
                scoreCase += w[g][i] * expected * group;
                scoreBatch += w[g][i] * expected * batch;
            }
            // Weighted normal equations for all three columns of the model.
            assertEquals(0, score0 / total, 1e-9);
            assertEquals(0, scoreCase / total, 1e-9);
            assertEquals(0, scoreBatch / total, 1e-9);
        }
        assertTrue(nonzeroCase && nonzeroBatch);
    }

    @Test void aDesignWithoutNamedInterceptDoesNotRestoreTheFirstColumn() throws IOException {
        var groups = new StringBuilder("sample\tcontrol\ttreated\n");
        for (int i = 0; i < N; i++)
            groups.append(SAMPLES[i]).append('\t').append(1 - i % 2).append('\t').append(i % 2).append('\n');
        Files.writeString(design, groups);
        Path out = run(0, "--design", design.toString());
        var residual = matrix(out, "residuals.tsv", SAMPLES);
        var adjusted = matrix(out, "adjusted.tsv", SAMPLES);
        for (int g = 0; g < GENES; g++) assertArrayEquals(residual[g], adjusted[g], 1e-10);
    }

    @Test void zeroLibraryRequiresAnExplicitReplacementAndMedianIncludesZero() throws IOException {
        for (var feature : values) feature[N - 1] = 0;
        double[] totals = writeCounts();
        run(2);
        run(2, "--zero-library", "reject");
        double[] ordered = totals.clone();
        Arrays.sort(ordered);
        totals[N - 1] = (ordered[3] + ordered[4]) / 2;
        assertNotEquals(ordered[4], totals[N - 1]);
        Path replaced = run(0, "--zero-library", "median");
        checkLogCpm(replaced, totals);
        assertTrue(Files.readString(replaced.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT).contains("median"));
        totals[0] += 100.5;
        totals[N - 1] += 53.75;
        writeSizes(totals);
        checkLogCpm(run(0, "--libraries", sizes.toString()), totals);
    }

    @Test void invalidCountsAndDuplicateLabelsFailWithoutPartialMatrices() throws IOException {
        String original = Files.readString(counts);
        for (String invalid : List.of("-1", "NaN", "Infinity", "NA")) {
            Files.writeString(counts, original.replace("gene0\t0.0\t", "gene0\t" + invalid + "\t"));
            run(2);
        }
        Files.writeString(counts, original.replace("gene1\t", "gene0\t"));
        run(2);
        Files.writeString(counts, original.replace("S1\tS2", "S1\tS1"));
        run(2);
    }

    @Test void designMustMatchSamplesExactlyAndBeFullRank() throws IOException {
        String original = Files.readString(design);
        String file = design.toString();
        for (String invalid : List.of(original.replace("S1\t1\t", "S1\t0\t"),
                original.replace("S2\t1\t", "S1\t1\t"),
                original.replace("S8\t1\t", "unknown\t1\t"),
                original.replace("case\tbatch", "case\tcase"))) {
            Files.writeString(design, invalid);
            run(2, "--design", file);
        }
        var lines = new ArrayList<>(original.lines().toList());
        java.util.Collections.swap(lines, 1, 2);
        Files.write(design, lines);
        run(2, "--design", file);
        var singular = new StringBuilder("sample\t(Intercept)\tfirst\tsecond\n");
        for (int i = 0; i < N; i++)
            singular.append(SAMPLES[i]).append("\t1\t").append(i).append('\t').append(i * 2).append('\n');
        Files.writeString(design, singular);
        run(2, "--design", file);
    }

    @Test void suppliedSizesMustBePositiveFiniteAndAlignedToEverySample() throws IOException {
        double[] totals = writeCounts();
        for (double bad : new double[]{0, -1, Double.NaN, Double.POSITIVE_INFINITY}) {
            double[] invalid = totals.clone();
            invalid[2] = bad;
            writeSizes(invalid);
            run(2, "--libraries", sizes.toString());
        }
        writeSizes(Arrays.copyOf(totals, N - 1));
        run(2, "--libraries", sizes.toString());
        writeSizes(totals);
        var lines = Files.readAllLines(sizes);
        java.util.Collections.swap(lines, 2, 3);
        Files.write(sizes, lines);
        run(2, "--libraries", sizes.toString());
        lines.set(2, lines.get(3));
        Files.write(sizes, lines);
        run(2, "--libraries", sizes.toString());
    }

    @Test void invalidKeepSpanAndReplacementOptionsAreRejected() throws IOException {
        for (String keep : List.of(INTERCEPT, "unlisted", "case,case", "case,absent"))
            run(2, "--design", design.toString(), "--keep", keep);
        for (String span : List.of("0", "-0.1", "NaN", "invalid"))
            run(2, "--span", span);
        run(2, "--zero-library", "mean");
    }

    @Test void unavailableCountsDesignOrLibraryInputsSkipRatherThanUsingDefaults() throws IOException {
        String absent = dir.resolve("absent.tsv").toString();
        run(3, "--design", absent);
        run(3, "--libraries", absent);
        counts = Path.of(absent);
        run(3);
    }
}
