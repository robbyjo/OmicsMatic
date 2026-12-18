/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SplitPipeQcTest {
    private static final String HEADER = "cell_barcode\tBatch\ttotal_counts\tpct_counts_mt\tdoublet_scores\n";
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();

    private Map<String, Long> run(String rows) throws IOException {
        Path input = Files.writeString(dir.resolve("input.tsv"), HEADER + rows);
        return SplitPipeQc.run(input, dir, warnings);
    }

    private Map<String, String> row(String name, int number) throws IOException {
        var lines = Files.readAllLines(dir.resolve("qc-" + name + ".tsv"));
        String[] header = lines.get(0).split("\t"), fields = lines.get(number).split("\t");
        assertEquals(header.length, fields.length);
        var result = new HashMap<String, String>();
        for (int i = 0; i < header.length; i++) assertNull(result.put(header[i], fields[i]));
        return result;
    }

    @Test void interpolatesLinearlyAndRejectsPercentileTies() throws IOException {
        var metrics = run("x\tA\t300\t1\t0.1\ny\tA\t450\t2\t0.2\nz\tA\t600\t2\t0.3\n"
                + "w\tB\t400\t1\t0.2\n");
        var first = row("batches", 1);
        assertEquals(585, Double.parseDouble(first.get("p95_total_counts")), 1e-12);
        assertEquals(0.29, Double.parseDouble(first.get("p95_doublet_scores")), 1e-12);
        assertEquals("2.0", first.get("p95_pct_counts_mt"));
        assertEquals("false", row("decisions", 2).get("lt_p95_pct_counts_mt"));
        assertEquals("0", row("batches", 2).get("strict_pass"));
        assertEquals(1L, metrics.get("output_rows"));
        assertEquals(1L, metrics.get("qualified_output_rows"));
        assertEquals(HEADER + "x\tA\t300\t1\t0.1\n", Files.readString(dir.resolve("qc-kept.tsv")));
        assertEquals(1, Files.readAllLines(dir.resolve("qc-differences.tsv")).size());
    }

    @Test void inclusiveFiltersApplyInOrderAndOnlyExactBatch5IsStricter() throws IOException {
        var metrics = run("c1\tbatch5\t250\t10\t0.1\nc2\tbatch5\t50000\t5\t0.2\n"
                + "c3\tbatch5\t249\t2\t0.2\nc4\tbatch5\t450\t10.01\t0.4\n"
                + "c5\tbatch5\t50001\t4\t0.4\nc6\tbatch5\t80000\t15\t0.8\n"
                + "b1\tBatch5\t500\t5\t0.2\nb2\tBatch5\t499\t5\t0.2\n"
                + "b3\tBatch5\t500\t5.01\t0.2\nb4\tBatch5\t60000\t20\t0.95\n");
        for (String prefix : List.of("source_", "qualified_")) {
            assertEquals(8L, metrics.get(prefix + "member"));
            assertEquals(7L, metrics.get(prefix + "ge250"));
            assertEquals(6L, metrics.get(prefix + "mt_le10"));
            assertEquals(5L, metrics.get(prefix + "le50000"));
            assertEquals(4L, metrics.get(prefix + "batch5_ge500"));
            assertEquals(3L, metrics.get(prefix + "batch5_mt_le5"));
        }
        assertEquals(HEADER + "c1\tbatch5\t250\t10\t0.1\nc2\tbatch5\t50000\t5\t0.2\nb1\tBatch5\t500\t5\t0.2\n",
                Files.readString(dir.resolve("qc-kept.tsv")));
    }

    @Test void gzipPreservesRowsAndDistinguishesCrossBatchAndWithinBatchReentry() throws IOException {
        String first = "A\tBatch2\t1000\t3\t0.9\nA\tBatch1\t400\t2\t0.1\n";
        String last = "C\tBatch2\t300\t1\t0.1\nD\tBatch2\t500\t2\t0.2\nD\tBatch2\t1200\t1\t0.5\n";
        Path file = dir.resolve("input.tsv.gz");
        try (var out = new GZIPOutputStream(Files.newOutputStream(file))) {
            out.write((HEADER + first + "B\tBatch1\t800\t4\t0.7\n" + last).getBytes(StandardCharsets.UTF_8));
        }
        var metrics = SplitPipeQc.run(file, dir, warnings);
        assertEquals(6L, metrics.get("input_rows"));
        assertEquals(3L, metrics.get("strict_pass"));
        assertEquals(4L, metrics.get("qualified_output_rows"));
        assertEquals(5L, metrics.get("output_rows"));
        assertEquals(2L, metrics.get("repeated_barcodes"));
        assertEquals(1L, metrics.get("cross_batch_barcodes"));
        assertEquals(1L, metrics.get("repeated_batch_barcodes"));
        assertEquals(2L, metrics.get("difference_rows"));
        assertEquals(HEADER + first + last, Files.readString(dir.resolve("qc-kept.tsv")));
        assertEquals("Batch2", row("batches", 1).get("Batch"));
        assertEquals("4", row("batches", 1).get("source_member"));
        assertEquals("3", row("batches", 1).get("qualified_member"));
        assertEquals("1", row("differences", 1).get("input_row"));
        assertEquals("false", row("differences", 1).get("qualified_member"));
        assertEquals("true", row("differences", 1).get("source_member"));
        assertEquals("6", row("differences", 2).get("input_row"));
        assertEquals("true", row("differences", 2).get("qualified_member"));
        assertEquals("false", row("differences", 2).get("strict_pass"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("qc-differences.tsv")));
    }

    @Test void sameBarcodeDoesNotOverrideLaterThresholds() throws IOException {
        var metrics = run("a\tBatch1\t300\t1\t.1\nz\tBatch1\t700\t3\t.3\na\tBatch5\t300\t1\t.1\n");
        assertEquals(2L, metrics.get("source_member"));
        assertEquals(1L, metrics.get("output_rows"));
        assertEquals("false", row("differences", 1).get("source_batch5_ge500"));
        assertEquals("true", row("differences", 1).get("source_le50000"));
    }

    @Test void rejectsAmbiguousOrMissingInputBeforeWritingReports() throws IOException {
        Path badHeader = Files.writeString(dir.resolve("bad.tsv"), HEADER.replace("Batch", "batch"));
        assertThrows(IOException.class, () -> SplitPipeQc.run(badHeader, dir, warnings));
        for (String input : List.of("", "x\tA\t250\tNaN\t0.1", "x\tA\t250\t101\t0.1",
                "x\tA\t250\t0\t1.1", "x\tA\t-1\t0\t.1", "x\t\t300\t1\t0",
                "x\tA\t300\t1\t", "x\tA\t300\t1\t0\textra")) {
            assertThrows(IOException.class, () -> run(input));
        }
        assertFalse(Files.exists(dir.resolve("qc-kept.tsv")));
    }
}
