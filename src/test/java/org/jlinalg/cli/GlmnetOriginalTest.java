/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;
import static org.junit.jupiter.api.Assumptions.assumeTrue;

class GlmnetOriginalTest {
    @TempDir Path temp;

    private static GlmnetInput fixture(String family, double[] grid) {
        int n = 48;
        String[] ids = new String[n];
        int[] folds = new int[n];
        double[] y = new double[n];
        double[][] x = new double[n][3];
        for (int i = 0; i < n; i++) {
            ids[i] = "unit " + i;
            folds[i] = 1 + i % 4;
            x[i] = new double[]{i % 7, (i * 13) % 11, i % 5};
            y[i] = family.equals("gaussian") ? 2 * x[i][0] - x[i][1] + i % 3 : i % 3 == 0 ? 1 : 0;
        }
        ids[0] = "001";
        ids[1] = "NA";
        ids[2] = "\"abc\"";
        ids[3] = "zèbre";
        return new GlmnetInput(ids, new String[]{"NA", "\"x\"", "étude"}, x, y, folds, grid, 0.5, family, true, true);
    }

    private static String rscript() {
        String value = System.getenv("OMICSMATIC_TEST_RSCRIPT");
        assumeTrue(value != null && !value.isBlank(), "Set OMICSMATIC_TEST_RSCRIPT to run genuine glmnet integration tests");
        return value;
    }

    private static List<CSVRecord> read(Path table) throws IOException {
        try (var reader = Files.newBufferedReader(table, StandardCharsets.UTF_8);
             var csv = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(reader)) {
            return csv.getRecords();
        }
    }

    @Test void missingExecutableReturnsActionAndRetiresInputs() throws Exception {
        var e = assertThrows(VariantScoreAnalysis.Unavailable.class, () -> GlmnetOriginal.fit(
                fixture("gaussian", new double[]{1, 0.3}), temp, temp.resolve("no-such-Rscript").toString()));
        assertTrue(e.getMessage().contains("--rscript"));
        try (var files = Files.list(temp)) {
            assertFalse(files.anyMatch(p -> p.getFileName().toString().startsWith(".glmnet-r-")));
        }
    }

    @Test void gaussianExplicitGridPreservesQuotedAndUnicodeIdentifiers() throws Exception {
        var data = fixture("gaussian", new double[]{10, 1, 0.3});
        GlmnetOriginal.fit(data, temp, rscript());
        var path = read(temp.resolve("path.tsv"));
        assertEquals(3, path.size());
        assertEquals(10, Double.parseDouble(path.get(0).get("lambda")));
        var pred = read(temp.resolve("predictions.tsv"));
        assertEquals(48 * 3, pred.size());
        for (int i = 0; i < 48; i++) assertEquals(data.sampleIds()[i], pred.get(i).get("sample_id"));
        var coefs = read(temp.resolve("coefficients.tsv"));
        assertEquals(12, coefs.size());
        assertEquals("(Intercept)", coefs.get(0).get("term"));
        for (int j = 0; j < 3; j++) assertEquals(data.featureNames()[j], coefs.get(j + 1).get("term"));
    }

    @Test void automaticBinomialPredictionsUseProbabilityScale() throws Exception {
        GlmnetOriginal.fit(fixture("binomial", new double[0]), temp, rscript());
        var path = read(temp.resolve("path.tsv"));
        assertTrue(path.size() > 2);
        var predictions = read(temp.resolve("predictions.tsv"));
        assertEquals(48 * path.size(), predictions.size());
        for (var row : predictions) {
            double p = Double.parseDouble(row.get("prediction"));
            assertTrue(p >= 0 && p <= 1);
        }
        var selected = read(temp.resolve("selection.tsv"));
        assertEquals(List.of("lambda.min","lambda.1se"), selected.stream().map(r -> r.get("rule")).toList());
    }

    @Test void priorCvCallsContinuesTheOriginalFoldStream() throws Exception {
        var data = fixture("gaussian", new double[0]);
        double[] alphas = {0.1, 0.9};
        Path full = Files.createDirectory(temp.resolve("full"));
        Path continued = Files.createDirectory(temp.resolve("continued"));
        GlmnetOriginal.stability(data, full, rscript(), 42, 2, alphas, 0);
        GlmnetOriginal.stability(data, continued, rscript(), 42, 1, alphas, 2);
        var reference = read(full.resolve("alpha-search.tsv"));
        var resumed = read(continued.resolve("alpha-search.tsv"));
        assertEquals(4, reference.size());
        assertEquals(2, resumed.size());
        for (int j = 0; j < alphas.length; j++)
            for (String column : List.of("alpha", "lambda_min", "min_cvm", "selected"))
                assertEquals(reference.get(2 + j).get(column), resumed.get(j).get(column));
        assertNotEquals(reference.get(0).get("min_cvm"), resumed.get(0).get("min_cvm"));
        assertFalse(Files.readString(full.resolve("runtime.tsv")).contains("prior_cv_calls"));
        assertTrue(Files.readString(continued.resolve("runtime.tsv")).contains("prior_cv_calls\t2"));
    }

    @Test void seedReproducesStabilityAndRetainsExcludedFeatures() throws Exception {
        var data = fixture("gaussian", new double[0]);
        for (double[] row : data.x()) row[2] = 0;
        Path a = Files.createDirectory(temp.resolve("first"));
        Path b = Files.createDirectory(temp.resolve("second"));
        for (Path dir : List.of(a,b)) GlmnetOriginal.stability(data, dir, rscript(), 42, 2, new double[]{0.1, 0.9}, 0);
        for (String name : List.of("stability.tsv","repeated-coefficients.tsv","alpha-search.tsv","tuning.tsv","features.tsv")) {
            assertArrayEquals(Files.readAllBytes(a.resolve(name)), Files.readAllBytes(b.resolve(name)));
        }
        assertEquals(4, read(a.resolve("alpha-search.tsv")).size());
        assertEquals(2, read(a.resolve("stability.tsv")).size());
        assertEquals("FALSE", read(a.resolve("features.tsv")).get(2).get("retained"));
    }
}
