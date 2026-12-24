/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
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
import java.util.Comparator;
import java.util.List;
import java.util.Locale;
import java.util.stream.IntStream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RegenieQtFitTest {
    @TempDir Path dir;
    private Path prefix, traits, covariates;

    // Each full block has two identical SNPs. This gives a closed-form ridge solution
    // even though the unpenalized matrix is singular. Chromosome 1 ends with one SNP.
    private static final int N = 27;
    private static final int[] BLOCKS = {0, 0, 1, 2, 2, 3, 3};
    private static final int[] CHROM = {1, 1, 3, 7};
    private static final double[] H2 = {.01, .25, .5, .75, .99};

    private static int count(int i, int block) {
        return switch (block) {
            case 0 -> i % 3;
            case 1 -> (i/3 + i/7) % 3;
            case 2 -> i == 5 ? -1 : (i/2 + i/5) % 3;
            default -> (i/4 + i/3 + 1) % 3;
        };
    }

    private static int trait(int i) {
        return (i*i + 3*i + 11) % 19 + 3 * count(i, 0);
    }

    @BeforeEach void prepare() throws IOException {
        prefix = dir.resolve("panel");
        var fam = new StringBuilder();
        for (int i = 0; i < N; i++) fam.append("F s").append(i).append(" 0 0 1 -9\n");
        Files.writeString(Path.of(prefix + ".fam"), fam);
        writeGenotypes(false, false);
        traits = dir.resolve("phenotypes.tsv");
        covariates = dir.resolve("covariates.tsv");
        writeTables(false, false);
    }

    private void writeGenotypes(boolean oneChromosome, boolean monomorphic) throws IOException {
        var bim = new StringBuilder();
        var bed = new ByteArrayOutputStream();
        bed.writeBytes(new byte[]{0x6c, 0x1b, 1});
        for (int j = 0; j < BLOCKS.length; j++) {
            int block = BLOCKS[j];
            bim.append(oneChromosome ? 1 : CHROM[block]).append(" rs").append(j)
               .append(" 0 ").append(100 + j).append(" A G\n");
            for (int start = 0; start < N; start += 4) {
                int packed = 0;
                for (int i = start; i < Math.min(start + 4, N); i++) {
                    int copies = monomorphic && j == 2 ? 0 : count(i, block);
                    int code = switch (copies) { case 2 -> 0; case 1 -> 2; case 0 -> 3; default -> 1; };
                    packed |= code << (2*(i-start));
                }
                bed.write(packed);
            }
        }
        Files.writeString(Path.of(prefix + ".bim"), bim);
        Files.write(Path.of(prefix + ".bed"), bed.toByteArray());
    }

    private void writeTables(boolean incomplete, boolean cubic) throws IOException {
        var y = new StringBuilder("FID\tIID\tY1\n");
        var c = new StringBuilder("FID\tIID\tV1\tV2\tV3\n");
        for (int i = N-1; i >= 0; i--) {
            int value = trait(i);
            if (!incomplete || i != 0) {
                y.append("F\ts").append(i).append('\t');
                if (incomplete && i == 11) y.append("NA");
                else y.append(cubic ? value*value*value + 7 : value);
                y.append('\n');
            }
            int id = (i * 7) % N;
            c.append("F\ts").append(id);
            for (int group = 1; group <= 3; group++) {
                c.append('\t');
                if (incomplete && id == 12 && group == 2) c.append("NA");
                else c.append(id % 4 == group ? 1 : 0);
            }
            c.append('\n');
        }
        Files.writeString(traits, y);
        Files.writeString(covariates, c);
    }

    private static void invoke(int expected, List<String> args) {
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int code = RegenieToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, bytes.toString(UTF_8));
        }
        if (expected != 0) assertFalse(bytes.toString(UTF_8).isBlank());
    }

    private Path fit(int expected, String name, String... overrides) {
        Path output = dir.resolve(name);
        var args = new ArrayList<>(List.of("--method", "qt-fit-java", "--genotypes", prefix.toString(),
                "--phenotypes", traits.toString(), "--phenotype-columns", "Y1",
                "--covariates", covariates.toString(), "--covariate-columns", "V1,V2,V3",
                "--genome-build", "b37", "--allele-order", "last", "--block-size", "2",
                "--folds", "5", "--rint", "false", "--out", output.toString()));
        for (int i = 0; i < overrides.length; i += 2) {
            int at = args.indexOf(overrides[i]);
            if (at < 0) args.addAll(List.of(overrides[i], overrides[i+1]));
            else args.set(at+1, overrides[i+1]);
        }
        invoke(expected, args);
        assertEquals(expected == 0, Files.isRegularFile(output.resolve("regenie-model.json")));
        return output;
    }

    private Path stepTwo(int expected, Path model, String name) {
        Path output = dir.resolve(name);
        invoke(expected, List.of("--method", "qt-java", "--genotypes", prefix.toString(),
                "--model", model.toString(), "--genome-build", "b37", "--phenotype-columns", "Y1",
                "--allele-order", "last", "--min-mac", "1", "--out", output.toString()));
        Path results = output.resolve("results.tsv");
        assertEquals(expected == 0, Files.isRegularFile(results));
        return results;
    }

    private static List<Integer> sortedSamples(int... excluded) {
        return IntStream.range(0, N).filter(i -> Arrays.stream(excluded).noneMatch(x -> x == i))
                .boxed().sorted(Comparator.comparing(i -> "F_s" + i)).toList();
    }

    private static double[][] predictions(Path fit, List<Integer> ids) throws IOException {
        var lines = Files.readAllLines(fit.resolve("predictions/p0.loco"));
        assertEquals(24, lines.size());
        var header = new ArrayList<>(List.of("FID_IID"));
        for (int id : ids) header.add("F_s" + id);
        assertEquals(header, List.of(lines.get(0).strip().split("\\s+")));
        double[][] pred = new double[24][N];
        for (int chr = 1; chr <= 23; chr++) {
            String[] cells = lines.get(chr).strip().split("\\s+");
            assertEquals(chr, Integer.parseInt(cells[0]));
            assertEquals(ids.size()+1, cells.length);
            for (int j = 0; j < ids.size(); j++) {
                double value = Double.parseDouble(cells[j+1]);
                assertTrue(Double.isFinite(value));
                pred[chr][ids.get(j)] = value;
            }
        }
        return pred;
    }

    // Independent small-panel oracle. With the three disjoint indicators and an
    // intercept, projecting away covariates is just subtracting four group means.
    private static void standardize(double[] data, int groups) {
        double norm = 0;
        for (int group = 0; group < groups; group++) {
            double mean = 0;
            int n = 0;
            for (int i = group; i < N; i += groups) { mean += data[i]; n++; }
            for (int i = group; i < N; i += groups) {
                data[i] -= mean/n;
                norm += data[i]*data[i];
            }
        }
        double sd = Math.sqrt(norm/(N-groups));
        for (int i = 0; i < N; i++) data[i] /= sd;
    }

    // Four successive folds of five, then one of seven, all in original FAM order.
    private static int fold(int i) {
        return Math.min(i/5, 4);
    }

    private static double[][] predictors(double[] y) {
        double[][] x = new double[CHROM.length * H2.length][N];
        for (int block = 0; block < CHROM.length; block++) {
            double[] g = new double[N];
            for (int i = 0; i < N; i++) g[i] = count(i, block);
            if (block == 2) g[5] = (Arrays.stream(g).sum()+1)/(N-1);
            standardize(g, 4);
            int copies = block == 1 ? 1 : 2;
            for (int h = 0; h < H2.length; h++) {
                double[] column = x[block*H2.length+h];
                double lambda = BLOCKS.length * (1-H2[h])/H2[h];
                for (int i = 0; i < N; i++) {
                    double gy = 0, gg = 0;
                    for (int j = 0; j < N; j++) if (fold(j) != fold(i)) {
                        gy += g[j]*y[j];
                        gg += g[j]*g[j];
                    }
                    column[i] = g[i]*gy/(gg + lambda/copies);
                }
                standardize(column, 1);
            }
        }
        return x;
    }

    private static double[] coefficients(double[][] x, double[] y, int test, double tau) {
        // Form each training system directly and solve it with pivoted elimination.
        int p = x.length;
        double[][] a = new double[p][p+1];
        for (int j = 0; j < p; j++) {
            a[j][j] = tau;
            for (int i = 0; i < N; i++) if (fold(i) != test) {
                for (int k = 0; k < p; k++) a[j][k] += x[j][i]*x[k][i];
                a[j][p] += x[j][i]*y[i];
            }
        }
        for (int j = 0; j < p; j++) {
            for (int k = j+1; k < p; k++) {
                if (Math.abs(a[k][j]) > Math.abs(a[j][j])) {
                    double[] row = a[j]; a[j] = a[k]; a[k] = row;
                }
            }
            double pivot = a[j][j];
            assertTrue(Math.abs(pivot) > 1e-10);
            for (int k = j; k <= p; k++) a[j][k] /= pivot;
            for (int k = 0; k < p; k++) if (k != j) {
                double scale = a[k][j];
                for (int m = j; m <= p; m++) a[k][m] -= scale*a[j][m];
            }
        }
        return Arrays.stream(a).mapToDouble(row -> row[p]).toArray();
    }

    @Test void matchesIndependentHeldOutRegressionAndAllChromosomeRows() throws IOException {
        Path fit = fit(0, "full");
        double[] y = IntStream.range(0, N).mapToDouble(RegenieQtFitTest::trait).toArray();
        standardize(y, 4);
        double[][] x = predictors(y);
        double[] errors = new double[H2.length];
        double[][][] sums = new double[H2.length][24][N];
        int best = 0;
        for (int h = 0; h < H2.length; h++) {
            double tau = x.length * (1-H2[h])/H2[h];
            for (int test = 0; test < 5; test++) {
                double[] beta = coefficients(x, y, test, tau);
                for (int i = 0; i < N; i++) if (fold(i) == test) {
                    for (int j = 0; j < beta.length; j++) {
                        double term = x[j][i]*beta[j];
                        sums[h][0][i] += term;
                        sums[h][CHROM[j/H2.length]][i] += term;
                    }
                    errors[h] += Math.pow(y[i]-sums[h][0][i], 2)/N;
                }
            }
            if (errors[h] < errors[best]) best = h;
        }
        try (var cv = AnalysisFileSupport.open(fit.resolve("cv.tsv"), "h2", "penalty", "mse", "selected")) {
            var rows = cv.getRecords();
            assertEquals(H2.length, rows.size());
            for (int h = 0; h < H2.length; h++) {
                var row = rows.get(h);
                assertEquals(H2[h], Double.parseDouble(row.get("h2")), 1e-12);
                assertEquals(x.length * (1-H2[h])/H2[h], Double.parseDouble(row.get("penalty")), 1e-9);
                assertEquals(errors[h], Double.parseDouble(row.get("mse")), 1e-8);
                assertEquals(Boolean.toString(h == best), row.get("selected"));
            }
        }
        var actual = predictions(fit, sortedSamples());
        var flipped = predictions(fit(0, "reverse", "--allele-order", "first"), sortedSamples());
        for (int c = 1; c <= 23; c++) {
            for (int i = 0; i < N; i++) {
                double expected = sums[best][0][i] - sums[best][c][i];
                assertEquals(expected, actual[c][i], 5.1e-6 * Math.max(1, Math.abs(expected)), c + " s" + i);
            }
            assertArrayEquals(actual[c], flipped[c], 1e-8);
        }
    }

    @Test void reportsMissingRowsAndExcludesThemFromPredictionsAndStepTwo() throws IOException {
        writeTables(true, false);
        Path model = fit(0, "missing-rows");
        predictions(model, sortedSamples(0, 11, 12));
        String warnings = Files.readString(model.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT);
        assertTrue(warnings.matches("(?s).*(sample|exclu|missing|incomplete).*"));
        try (var table = AnalysisFileSupport.open(stepTwo(0, model, "test-subset"), "ID", "N", "BETA", "SE")) {
            var rows = table.getRecords();
            assertEquals(BLOCKS.length, rows.size());
            for (var row : rows) {
                // One imputed genotype in each SNP of block 2 is unobserved at test time.
                int index = Integer.parseInt(row.get("ID").substring(2));
                assertEquals(N - 3 - (BLOCKS[index] == 2 ? 1 : 0), Integer.parseInt(row.get("N")));
                assertTrue(Double.isFinite(Double.parseDouble(row.get("BETA"))));
                assertTrue(Double.parseDouble(row.get("SE")) > 0);
            }
        }
    }

    @Test void rintPreservesTiedRanksAndSealedModelDetectsAlteredPredictions() throws IOException {
        var ordinary = predictions(fit(0, "ordinary"), sortedSamples());
        Path model = fit(0, "rank", "--rint", "true");
        var ranked = predictions(model, sortedSamples());
        writeTables(false, true); // Strictly increasing transform also keeps all ties.
        var transformed = predictions(fit(0, "cubic", "--rint", "true"), sortedSamples());
        assertFalse(Arrays.equals(ordinary[23], ranked[23]));
        for (int chr = 1; chr <= 23; chr++) assertArrayEquals(ranked[chr], transformed[chr], 1e-9);
        Path metadata = model.resolve("regenie-model.json");
        String seal = FollowupSupport.hash(metadata);
        stepTwo(0, model, "ranked-step-two");
        assertEquals(seal, FollowupSupport.hash(metadata));
        Path loco = model.resolve("predictions/p0.loco");
        var rows = Files.readAllLines(loco);
        String[] fields = rows.get(1).strip().split("\\s+");
        fields[1] = Double.toString(Double.parseDouble(fields[1])+0.1);
        rows.set(1, String.join(" ", fields));
        Files.write(loco, rows);
        stepTwo(2, model, "tampered");
    }

    @Test void rejectsInvalidFoldsAndStepTwoOptions() {
        fit(2, "one-fold", "--folds", "1");
        fit(2, "excess-folds", "--folds", Integer.toString(N+1));
        fit(2, "wrong-options", "--min-mac", "2");
    }

    @Test void invalidMarkersFailAndMissingBedSkipsWithWarnings() throws IOException {
        writeGenotypes(true, false);
        assertWarning(fit(2, "one-chromosome"));
        writeGenotypes(false, true);
        assertWarning(fit(2, "monomorphic"));
        Path absent = dir.resolve("no-bed");
        for (String ext : List.of(".bim", ".fam")) Files.copy(Path.of(prefix + ext), Path.of(absent + ext));
        assertWarning(fit(3, "missing-files", "--genotypes", absent.toString()));
    }

    private static void assertWarning(Path fit) throws IOException {
        assertFalse(Files.readString(fit.resolve("WARNINGS.md")).isBlank());
        assertFalse(Files.exists(fit.resolve("predictions/p0.loco")));
    }
}
