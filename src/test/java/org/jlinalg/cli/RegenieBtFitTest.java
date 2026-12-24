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
import java.util.HashSet;
import java.util.List;
import java.util.stream.IntStream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RegenieBtFitTest {
    @TempDir Path dir;
    private Path prefix, phenotypes, covariates;
    private static final int N = 500;
    private static final String LOCO = "predictions/p0.loco";

    @BeforeEach void prepare() throws Exception {
        Path fixtures = Path.of(getClass().getResource("/regenie/example_3chr.bed").toURI()).getParent();
        prefix = fixtures.resolve("example_3chr");
        phenotypes = fixtures.resolve("phenotype_bin.txt");
        covariates = fixtures.resolve("covariates.txt");
    }

    private Path invoke(int expected, String method, String name, String... options) {
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("regenie-tools", "--method", method,
                "--genotypes", prefix.toString(), "--phenotype-columns", "Y1",
                "--genome-build", "b37", "--allele-order", "last", "--out", out.toString(),
                "--no-config", "--no-log"));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int code = JLinAlgCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, bytes.toString(UTF_8));
        }
        if (expected != 0) assertFalse(bytes.toString(UTF_8).isBlank());
        return out;
    }

    private Path fit(int expected, String name, Path traits, String coding, String... extras) {
        var args = new ArrayList<>(List.of("--phenotypes", traits.toString(), "--binary-coding", coding,
                "--covariates", covariates.toString(), "--covariate-columns", "V1,V2,V3",
                "--block-size", "100", "--folds", "5"));
        args.addAll(List.of(extras));
        Path out = invoke(expected, "bt-fit-java", name, args.toArray(String[]::new));
        assertEquals(expected == 0, Files.isRegularFile(out.resolve("regenie-model.json")));
        assertEquals(expected == 0, Files.isRegularFile(out.resolve(LOCO)));
        return out;
    }

    private Path testModel(int expected, Path model, String name) {
        Path out = invoke(expected, "bt-java", name, "--model", model.toString(), "--min-mac", "1");
        Path results = out.resolve("results.tsv");
        assertEquals(expected == 0, Files.isRegularFile(results));
        return results;
    }

    private Path recode(String name, int shift, int caseLimit) throws IOException {
        var lines = Files.readAllLines(phenotypes);
        int cases = 0;
        for (int row = 1; row < lines.size(); row++) {
            String[] fields = lines.get(row).strip().split("\\s+");
            int y = Integer.parseInt(fields[2]);
            if (y == 1 && ++cases > caseLimit) y = 0;
            fields[2] = Integer.toString(y + shift);
            lines.set(row, String.join("\t", fields));
        }
        return Files.write(dir.resolve(name), lines);
    }

    private static double[][] predictions(Path model, String coding) throws IOException {
        var metadata = RegenieRuntime.object(model.resolve("regenie-model.json"));
        assertEquals("OmicsMatic-Java", metadata.get("engine"));
        assertEquals("bt-fit-java", metadata.get("method"));
        assertEquals("binary", metadata.get("trait"));
        assertEquals(coding, metadata.get("binary_coding"));
        assertEquals("complete", metadata.get("missing"));
        var hashes = (java.util.Map<?,?>) metadata.get("files_sha256");
        for (String file : List.of("phenotypes.tsv", "covariates.tsv", "predictions.list", LOCO))
            assertEquals(FollowupSupport.hash(model.resolve(file)), hashes.get(file), file);

        var lines = Files.readAllLines(model.resolve(LOCO));
        assertEquals(24, lines.size());
        var header = new ArrayList<>(List.of("FID_IID"));
        IntStream.rangeClosed(1, N).mapToObj(i -> i + "_" + i).sorted().forEach(header::add);
        assertEquals(header, List.of(lines.get(0).strip().split("\\s+")));
        double[][] values = new double[24][N];
        for (int chr = 1; chr <= 23; chr++) {
            String[] fields = lines.get(chr).strip().split("\\s+");
            assertEquals(chr, Integer.parseInt(fields[0]));
            assertEquals(N + 1, fields.length);
            for (int i = 0; i < N; i++) {
                values[chr][i] = Double.parseDouble(fields[i + 1]);
                assertTrue(Double.isFinite(values[chr][i]));
            }
        }
        return values;
    }

    @Test void fitsLeaveOneOutPredictionsAndPreservesThemAcrossBinaryEncodings() throws IOException {
        Path model = fit(0, "zero one", phenotypes, "0/1");
        var original = predictions(model, "0/1");
        Path coded = fit(0, "one two", recode("coded.txt", 1, N), "1/2");
        var alternate = predictions(coded, "1/2");
        for (int chr = 1; chr <= 23; chr++)
            assertArrayEquals(original[chr], alternate[chr], 1e-9);

        // Only chromosomes 1, 2, 3 occur in the panel. Each contributes twice
        // to the sum of these three LOCO rows and once to every absent row.
        for (int chr = 5; chr <= 23; chr++) assertArrayEquals(original[4], original[chr], 1e-9);
        for (int chr = 1; chr <= 3; chr++) assertFalse(Arrays.equals(original[chr], original[4]));
        for (int i = 0; i < N; i++) {
            double total = original[4][i];
            assertEquals(2 * total, original[1][i] + original[2][i] + original[3][i],
                    3e-5 * Math.max(1, Math.abs(total)));
        }

        // The nominal five folds switch to one per participant below 5,000 samples.
        try (var folds = AnalysisFileSupport.open(model.resolve("folds.tsv"), "FID_IID", "fold")) {
            var ids = new HashSet<String>();
            var assignments = new HashSet<String>();
            for (var row : folds) {
                assertTrue(ids.add(row.get("FID_IID")));
                assertTrue(assignments.add(row.get("fold")));
            }
            assertEquals(N, ids.size());
        }
        try (var blocks = AnalysisFileSupport.open(model.resolve("blocks.tsv"), "chromosome")) {
            assertEquals(List.of("1", "2", "2", "2", "2", "3"),
                    blocks.getRecords().stream().map(row -> row.get("chromosome")).toList());
        }
        assertFalse(Files.readString(model.resolve("WARNINGS.md")).isBlank());
        try (var cv = AnalysisFileSupport.open(model.resolve("cv.tsv"), "mean_nll", "selected")) {
            var rows = cv.getRecords();
            assertEquals(5, rows.size());
            double minimum = Double.POSITIVE_INFINITY, selected = Double.NaN;
            for (var row : rows) {
                double loss = Double.parseDouble(row.get("mean_nll"));
                assertTrue(Double.isFinite(loss) && loss > 0);
                minimum = Math.min(minimum, loss);
                if (Boolean.parseBoolean(row.get("selected"))) {
                    assertTrue(Double.isNaN(selected));
                    selected = loss;
                }
            }
            assertEquals(minimum, selected);
        }

        checkModelReuseAndTampering(model, coded, original[1][0]);
    }

    private void checkModelReuseAndTampering(Path model, Path coded, double firstValue) throws IOException {
        Path metadata = model.resolve("regenie-model.json");
        String seal = FollowupSupport.hash(metadata);
        Path results = testModel(0, model, "scan");
        assertEquals(seal, FollowupSupport.hash(metadata));
        assertEquals(-1L, Files.mismatch(results, testModel(0, coded, "recoded-scan")));
        try (var table = AnalysisFileSupport.open(results, "ID", "BETA", "SE")) {
            var rows = table.getRecords();
            assertFalse(rows.isEmpty());
            for (var row : rows) {
                assertTrue(Double.isFinite(Double.parseDouble(row.get("BETA"))));
                assertTrue(Double.parseDouble(row.get("SE")) > 0);
            }
        }

        Path prediction = model.resolve(LOCO);
        var lines = Files.readAllLines(prediction);
        String[] fields = lines.get(1).strip().split("\\s+");
        fields[1] = Double.toString(firstValue + 0.1);
        lines.set(1, String.join(" ", fields));
        Files.write(prediction, lines);
        testModel(2, model, "edited");
    }

    @Test void refusesInvalidCodingQuantitativeTransformOrFewerThanTenCases() throws IOException {
        fit(2, "unexpected-coding", phenotypes, "yes/no");
        fit(2, "mismatched-coding", phenotypes, "1/2");
        fit(2, "rint", phenotypes, "0/1", "--rint", "true");
        fit(2, "nine-cases", recode("rare.txt", 0, 9), "0/1");
    }
}
