/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.sql.DriverManager;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.genetics.PredictDb;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.jlinalg.cli.NextflowFiles.list;
import static org.jlinalg.cli.NextflowFiles.object;
import static org.junit.jupiter.api.Assertions.*;

class PredixcanPhiWorkflowTest {
    private static final String FIXTURE = "/org/jlinalg/genetics/metaxcan/workflow/";
    private static final PredictDb.Limits LIMITS = new PredictDb.Limits(1048576, 100, 100, 60);

    @TempDir Path temporary;

    @Test void estimatedModelReproducesOriginalSPrediXcanCalibrationAndReplays() throws Exception {
        Path root = temporary.toRealPath();
        Path source = root.resolve("source.db");
        copyInput("models/TissueA.db", source);
        // Start without the reference phi values. The job also indexes the authors' varID key.
        Class.forName("org.sqlite.JDBC");
        try (var db = DriverManager.getConnection("jdbc:sqlite:" + source);
             var sql = db.createStatement()) {
            sql.execute("ALTER TABLE extra DROP COLUMN phi");
            sql.execute("ALTER TABLE weights ADD COLUMN varID TEXT");
            sql.execute("UPDATE weights SET varID = rsid");
        }
        byte[] before = Files.readAllBytes(source);
        var original = PredictDb.read(source, LIMITS, () -> {});
        assertFalse(original.hasPhi());

        Path chi = Files.writeString(root.resolve("chi.tsv"), "G1.1\tG2.2\n" + "7\t0.5\n".repeat(3));
        Path out = root.resolve("estimated");
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int code = PredixcanCli.run(new String[]{"estimate-phi", "--method", "job",
                    "--chi-table", chi.toString(), "--sample-size", "10000", "--h2", "0.3",
                    "--model", source.toString(), "--out", out.toString()}, stream, stream);
            assertEquals(0, code, () -> log.toString(StandardCharsets.UTF_8));
        }

        Path model = out.resolve("model.db");
        assertArrayEquals(before, Files.readAllBytes(source));
        PredictDb.requireStandalone(source);
        PredictDb.requireStandalone(model);
        var estimated = PredictDb.read(model, LIMITS, () -> {});
        assertTrue(estimated.hasPhi());
        assertEquals(original.weights(), estimated.weights());
        assertEquals(Set.of("G1.1", "G2.2"), estimated.extra().keySet());
        assertEquals(0.002, estimated.extra().get("G1.1").phi(), 1e-14);
        assertEquals(0.0, estimated.extra().get("G2.2").phi(), 1e-14);

        // MetaXcan consumes a captured standalone model. Keep the estimated result intact.
        Path inputs = Files.createDirectories(root.resolve("inputs"));
        Path tissue = Files.createDirectory(inputs.resolve("models")).resolve("TissueA.db");
        Files.copy(model, tissue);
        Files.createDirectory(root.resolve("outputs"));
        copyInput("gwas.tsv", inputs.resolve("gwas.tsv"));
        copyInput("covariance.tsv", inputs.resolve("covariance.tsv"));
        var spec = calibratedSummary(inputs, tissue);
        var report = MetaxcanSummary.run(root, spec, false, () -> {});
        assertEquals(2L, report.get("summary_results"));
        assertMatchesOriginal(root.resolve("outputs/summary.tsv"));
        assertEquals(NextflowJson.json(report),
                NextflowJson.json(MetaxcanSummary.run(root, spec, true, () -> {})));
    }

    private void copyInput(String name, Path target) throws Exception {
        try (var in = getClass().getResourceAsStream(FIXTURE + "inputs/" + name)) {
            assertNotNull(in, name);
            Files.copy(in, target);
        }
    }

    private static MetaxcanRequest.Spec calibratedSummary(Path inputs, Path tissue) throws Exception {
        var request = MetaxcanToolsCli.example("summary");
        request.put("edition", "tag-0.8.1");
        request.put("genome_build", "synthetic TissueA control");
        request.put("capacity", MetaxcanInputTest.request().get("capacity"));
        var data = MetaxcanWorkflowTest.copy(object(request.get("data")));
        data.put("models", List.of(Map.of("name", "TissueA", "file", tissue.toString())));
        var gwas = MetaxcanWorkflowTest.copy(object(data.get("gwas")));
        gwas.put("file", inputs.resolve("gwas.tsv").toString());
        gwas.put("compression", "none");
        data.put("gwas", gwas);
        data.put("covariance", Map.of("file", inputs.resolve("covariance.tsv").toString(), "compression", "none"));
        request.put("data", data);
        var settings = MetaxcanWorkflowTest.copy(object(request.get("settings")));
        settings.put("calibration", Map.of("mode", "source-phi", "gwas_samples", 10000, "gwas_heritability", 0.3));
        request.put("settings", settings);
        return MetaxcanRequest.parse(request, false);
    }

    private void assertMatchesOriginal(Path summary) throws Exception {
        var expected = new HashMap<String, Map<?, ?>>();
        try (var in = getClass().getResourceAsStream(FIXTURE + "original-outputs.json")) {
            assertNotNull(in);
            var fixture = object(SimpleJson.parse(new String(in.readAllBytes(), StandardCharsets.UTF_8)));
            for (var item : list(fixture.get("records"))) {
                var record = object(item);
                if (!"tag-0.8.1".equals(record.get("source")) || !"calibrated".equals(record.get("case"))) continue;
                for (var entry : list(record.get("rows"))) {
                    var row = object(entry);
                    assertNull(expected.put((String) row.get("gene"), row));
                }
            }
        }
        assertEquals(Set.of("G1.1", "G2.2"), expected.keySet());
        try (var table = new MetaxcanTable(summary, false, "tab", 100,
                new MetaxcanTable.Budget(1048576, () -> {}), true)) {
            var header = table.header();
            for (List<String> row; (row = table.next()) != null;) {
                String gene = row.get(header.indexOf("gene"));
                assertEquals("TissueA", row.get(header.indexOf("model")));
                var golden = expected.remove(gene);
                assertNotNull(golden, gene);
                for (String field : List.of("uncalibrated_zscore", "uncalibrated_pvalue", "zscore", "pvalue",
                        "source_phi", "applied_phi")) {
                    String key = field.endsWith("_phi") ? "phi" : field;
                    double value = Double.parseDouble((String) golden.get(key));
                    assertEquals(value, Double.parseDouble(row.get(header.indexOf(field))),
                            Math.max(1e-12, Math.abs(value) * 2e-10), gene + " " + field);
                }
            }
        }
        assertTrue(expected.isEmpty(), () -> "Missing genes " + expected.keySet());
    }
}
