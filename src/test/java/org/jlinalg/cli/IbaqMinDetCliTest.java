/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class IbaqMinDetCliTest {
    @TempDir Path dir;
    private static final String DESIGN = "sample\tgroup\nw1\tWT\nw2\tWT\nw3\tWT\na1\tA\na2\tA\na3\tA\n";
    private static final String HEADER = "Protein IDs\tw1\tw2\tw3\ta1\ta2\ta3\n";
    private static final String DATA = HEADER
            + "P;X\t1\t2\t4\t16\t32\t0\n"
            + "Q\t1\t2\t4\t2\t4\t1\n"
            + "R\t1\t2\t4\t2\t4\t64\n"
            + "drop\t1\tNA\t0\t2\t4\t256\n";

    private record Run(Path out, String log) {}

    private Run run(int expected, String mode, String data, String... options) throws IOException {
        Path work = Files.createTempDirectory(dir, "case");
        Path table = Files.writeString(work.resolve("values.tsv"), data);
        Path design = Files.writeString(work.resolve("design.tsv"), DESIGN);
        Path dest = work.resolve("result");
        var args = new ArrayList<>(List.of(mode, "--input", table.toString(), "--design", design.toString(),
                "--out", dest.toString()));
        Collections.addAll(args, options);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            int actual = ProteinGroupsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, actual, log.toString(UTF_8));
        }
        if (expected != 0) {
            assertTrue(log.toString(UTF_8).contains("FAIL2"), log.toString(UTF_8));
            if (Files.exists(dest)) {
                assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("FAIL2"));
                try (var products = Files.list(dest)) {
                    assertFalse(products.anyMatch(p -> p.toString().endsWith(".tsv")));
                }
            }
        }
        return new Run(dest, log.toString(UTF_8));
    }

    private static List<Map<String,String>> rows(Path dir, String file) throws IOException {
        try (var table = AnalysisFileSupport.open(dir.resolve(file + ".tsv"))) {
            return table.getRecords().stream().map(r -> r.toMap()).toList();
        }
    }

    private static double number(Map<String,String> row, String key) {
        return Double.parseDouble(row.get(key));
    }

    @Test void implicitAndExplicitDefaultKeepTheOriginalOutputFiles() throws IOException {
        Path plain = run(0, "ibaq", DATA, "--reference", "WT").out();
        Path explicit = run(0, "ibaq", DATA, "--reference", "WT", "--mindet-q", "0.01").out();
        Path sweep = run(0, "ibaq", DATA, "--reference", "WT", "--mindet-grid", "1,0.01,0").out();
        for (String file : List.of("matrix", "quantiles", "imputed", "group-input", "group-summary",
                "contrasts", "excluded")) {
            String name = file + ".tsv";
            assertEquals(-1L, Files.mismatch(plain.resolve(name), explicit.resolve(name)), name);
            assertEquals(-1L, Files.mismatch(plain.resolve(name), sweep.resolve(name)), name);
        }
        assertEquals("sample\tobserved\tq01", Files.readAllLines(plain.resolve("quantiles.tsv")).get(0));
        assertEquals(.06, number(rows(plain, "imputed").get(0), "log2_value"), 1e-12);
        assertFalse(Files.exists(plain.resolve("mindet-quantiles.tsv")));
    }

    @Test void gridUsesRetainedObservationsAndPrimaryIndependentlyOfOrder() throws IOException {
        Path out = run(0, "ibaq", DATA, "--mindet-q", "0.5", "--mindet-grid", "1,0").out();
        assertEquals("sample\tobserved\tq\tlog2_value", Files.readAllLines(out.resolve("quantiles.tsv")).get(0));
        assertEquals("q\tprimary\tsample\tobserved\tmissing\tlog2_value",
                Files.readAllLines(out.resolve("mindet-quantiles.tsv")).get(0));
        var all = rows(out, "mindet-quantiles");
        assertEquals(18, all.size());
        var fills = all.stream().filter(row -> row.get("sample").equals("a3")).toList();
        assertEquals(3, fills.size());
        // Positive retained donors are 1 and 64. Interpolate after the log2 transform.
        for (int i = 0; i < fills.size(); i++) {
            var row = fills.get(i);
            assertEquals(i / 2.0, number(row, "q"));
            assertEquals(Boolean.toString(i == 1), row.get("primary"));
            assertEquals("2", row.get("observed"));
            assertEquals("1", row.get("missing"));
            assertEquals(3.0 * i, number(row, "log2_value"), 1e-12);
        }
        assertEquals(3, number(rows(out, "matrix").get(0), "a3"), 1e-12);
        assertEquals(3, number(rows(out, "imputed").get(0), "log2_value"), 1e-12);
        assertEquals(.5, number(rows(out, "quantiles").get(5), "q"));
        for (String file : List.of("mindet-contrasts", "mindet-stability", "mindet-summary"))
            assertFalse(Files.exists(out.resolve(file + ".tsv")));
    }

    @Test void changedCallsUseChosenPrimaryAndDoNotCarryFillsAcrossQuantiles() throws IOException {
        Path out = run(0, "ibaq", DATA, "--reference", "WT", "--mindet-q", "0.5",
                "--mindet-grid", "1,0,0.5").out();
        var rows = rows(out, "mindet-contrasts");
        assertEquals(9, rows.size());
        var target = rows.stream().filter(r -> "P;X".equals(r.get("protein_id"))).toList();
        assertEquals(3, target.size());
        for (int i = 0; i < target.size(); i++) {
            var row = target.get(i);
            assertEquals(i / 2.0, number(row, "q"));
            assertEquals(2.0 + i, number(row, "difference"), 1e-12);
            assertEquals("1", row.get("imputed_group"));
            assertEquals("0", row.get("imputed_reference"));
            for (String model : List.of("pooled", "welch")) {
                assertEquals(Boolean.toString(i > 0), row.get(model + "_pass"));
                assertEquals(Boolean.toString(i == 0), row.get(model + "_changed"));
            }
        }
        var stability = rows(out, "mindet-stability");
        assertEquals(3, stability.size());
        assertEquals("P;X", stability.get(0).get("protein_id"));
        var totals = rows(out, "mindet-summary");
        assertEquals(3, totals.size());
        for (String model : List.of("pooled", "welch")) {
            assertEquals("2", stability.get(0).get(model + "_passes"));
            assertEquals("CHANGES", stability.get(0).get(model + "_status"));
            assertEquals("1", totals.get(0).get(model + "_lost"));
            assertEquals("0", totals.get(1).get(model + "_lost"));
            assertEquals("0", totals.get(2).get(model + "_gained"));
        }
    }

    @Test void completeConstantRowsStayUnselectedAcrossSettings() throws IOException {
        Path out = run(0, "ibaq", HEADER + "flat\t1\t1\t1\t8\t8\t8\n",
                "--reference", "WT", "--mindet-grid", "0").out();
        var rows = rows(out, "mindet-contrasts");
        assertEquals(2, rows.size());
        for (var row : rows) {
            assertEquals(3, number(row, "difference"), 1e-12);
            for (String model : List.of("pooled", "welch")) {
                assertEquals(1, number(row, model + "_p"));
                assertEquals("false", row.get(model + "_pass"));
                assertEquals("false", row.get(model + "_changed"));
            }
        }
    }

    @Test void emptySampleRemainsMissingAndIsRejectedForTests() throws IOException {
        String data = HEADER + "only\t1\t2\t4\t8\t16\tNA\n";
        Run result = run(0, "ibaq", data, "--mindet-grid", "1");
        assertTrue(result.log().contains("No observed values for a3"), result.log());
        assertEquals("NA", rows(result.out(), "matrix").get(0).get("a3"));
        for (var row : rows(result.out(), "mindet-quantiles")) {
            if ("a3".equals(row.get("sample"))) assertEquals("NA", row.get("log2_value"));
        }
        run(2, "ibaq", data, "--reference", "WT", "--mindet-grid", "1");
    }

    @Test void malformedOrRepeatedProbabilitiesLeaveNoPartialTables() throws IOException {
        for (String value : List.of("NaN", "Infinity", "-0.1", "1.01", "1,0", "invalid"))
            run(2, "ibaq", DATA, "--mindet-q", value);
        for (String value : List.of("0,0.0", "1,,0", "0,", "1,NaN", "0,2", "0.01,0.010"))
            run(2, "ibaq", DATA, "--mindet-grid", value);
        run(2, "ibaq", DATA, "--mindet-q");
        run(2, "ibaq", DATA, "--mindet-grid");
    }

    @Test void correctedReporterModeRejectsBothMinDetOptions() throws IOException {
        String data = "Protein IDs\tReverse\tPotential contaminant\tOnly identified by site\tUnique peptides\t"
                + "w1\tw2\tw3\ta1\ta2\ta3\nP\t\t\t\t1\t1\t2\t3\t4\t5\t6\n";
        run(2, "tmt", data, "--mindet-q", "0.01");
        run(2, "tmt", data, "--mindet-grid", "0,1");
    }
}
