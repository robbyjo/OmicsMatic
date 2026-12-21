/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class SequenzaPeaksTest {
    @TempDir Path root;

    private static final String HEADER = "chrom\tstart\tend\ttumor_id\tmean_majCN\t#CHROM\tPOS\tmutCN\n";
    private static final String SIGNATURES = "tumor_id\tv3_1\n";
    private static final String DESCRIPTORS = "Descriptor\tchrom\tstart\tend\n";
    private static final String CENTROMERES = "chromosome\texclude_start\texclude_end\n";
    private static final String ONE = "chr2\t10\t100\tprivateA\t4\tchr2\t11\t1\n";
    private final Map<String, Object> metadata = new HashMap<>();
    private final List<String> warnings = new ArrayList<>();

    private List<Map<String, String>> run(String rows, String... optional) throws Exception {
        var opts = new HashMap<String, String>();
        opts.put("input", file(HEADER + rows));
        for (int i = 0; i < optional.length; i += 2) opts.put(optional[i], file(optional[i + 1]));
        Path dir = Files.createTempDirectory(root, "out");
        SequenzaPeaks.run(opts, dir, metadata, warnings);
        List<Map<String, String>> result = new ArrayList<>();
        try (var table = AnalysisFileSupport.open(dir.resolve("peaks.tsv"), "tumor_id", "pre", "post", "status")) {
            assertEquals(22, table.getHeaderNames().size());
            for (var row : table) {
                assertTrue(row.isConsistent());
                result.add(row.toMap());
            }
        }
        return result;
    }

    private String file(String text) throws IOException {
        return Files.writeString(Files.createTempFile(root, "test", ".tsv"), text).toString();
    }

    private static double number(Map<String, String> row, String column) {
        return Double.parseDouble(row.get(column));
    }

    @Test void divideBeforeRoundingRepeatedCopyNumbers() throws Exception {
        var row = run("chr2\t10\t100\tprivateA\t1.8\tchr2\t11\t1.35\n".repeat(9)).get(0);
        assertEquals(1.35, number(row,"cutoff"));
        assertEquals("0", row.get("pre"));
        assertEquals("9", row.get("post"));
        assertEquals("9", row.get("paper_unclassified"));
    }

    @Test void meanIsPerTumorPeakAndBothDefinitionsKeepStrictBoundaries() throws Exception {
        String rows = "chr2\t10\t100\tprivateA\t2\tchr2\t20\t3.01\n"
                + "chr2\t10\t100\tprivateA\t6\tchr2\t21\t3\n"
                + "chr2\t10\t100\tprivateA\t4\tchr2\t22\t0.75\n" + ONE
                + ONE.replace("privateA", "privateB");
        var result = run(rows, "signatures", SIGNATURES + "privateA\t12.5\nprivateB\t0\n",
                "descriptors", DESCRIPTORS + "A\tchr2\t10\t100\n");
        assertEquals(2, result.size());
        var row = result.get(0);
        assertEquals("4", row.get("mutations"));
        assertEquals(4, number(row, "meanCN"));
        assertEquals(3, number(row, "cutoff"));
        assertEquals("1", row.get("pre"));
        assertEquals("3", row.get("post"));
        assertEquals("1", row.get("paper_pre"));
        assertEquals("1", row.get("paper_post"));
        assertEquals("2", row.get("paper_unclassified"));
        assertEquals(.125, number(row, "pre_clocklike"));
        assertEquals(.375, number(row, "post_clocklike"));
        assertEquals(.25, number(row, "ratio"));
        assertEquals("2", row.get("n"));
        assertEquals("N_LE_30", row.get("status"));
        assertEquals(0, number(result.get(1), "pre_clocklike"));
        assertEquals(0, number(result.get(1), "post_clocklike"));
        assertEquals("NA", result.get(1).get("ratio"));
        assertEquals(1, metadata.get("zero_signatures"));
        assertFalse((warnings.toString() + metadata).contains("privateA"));
    }

    @Test void missingAuxiliaryDataPreservesCountsWithoutGuessingRatiosOrDescriptors() throws Exception {
        var row = run(ONE).get(0);
        assertEquals("1", row.get("post"));
        assertEquals("NO_DESCRIPTOR", row.get("status"));
        for (String key : List.of("Descriptor", "v3_1", "pre_clocklike", "post_clocklike", "ratio",
                "n", "q10", "q90", "retained")) assertEquals("NA", row.get(key));
        for (String name : List.of("--centromeres", "--signatures", "--descriptors"))
            assertTrue(warnings.stream().anyMatch(s -> s.contains(name)));
    }

    @Test void paddingIsInclusiveAndPartialOverlapIsRetained() throws Exception {
        String inside = "chr2\t1000000\t3000010\tA\t2\tchr2\t1500000\t2\n";
        var rows = run(inside + inside.replace("1000000", "999999") + inside.replace("3000010", "3000011")
                + inside.replace("chr2", "chr10"), "centromeres", CENTROMERES + "chr2\t2000000\t2000010\n");
        assertEquals(3, rows.size());
        assertEquals("3000011", rows.get(0).get("end"));
        assertEquals("999999", rows.get(1).get("start"));
        assertEquals("chr10", rows.get(2).get("chrom"));
        assertEquals(1, metadata.get("centromere_excluded_rows"));
    }

    @Test void allExcludedGivesAnEmptyTableAndActionableWarning() throws Exception {
        assertTrue(run(ONE, "centromeres", CENTROMERES + "chr2\t10\t100\n").isEmpty());
        assertTrue(warnings.stream().anyMatch(w -> w.contains("NO_RESULT")));
    }

    private List<Map<String, String>> cohort(int n, boolean missing) throws Exception {
        var rows = new StringBuilder();
        var signatures = new StringBuilder(SIGNATURES);
        for (int i = 0; i < n; i++) {
            String id = "T" + i;
            signatures.append(id).append('\t').append(missing && i == 0 ? "NA" : "100").append('\n');
            for (int j = 0; j < n - 1; j++) {
                rows.append(i % 2 == 0 ? "chr2\t10\t100\t" : "chr2\t11\t101\t")
                        .append(id).append("\t4\tchr2\t").append(j + 20).append(j < i ? "\t4\n" : "\t1\n");
            }
        }
        return run(rows.toString(), "signatures", signatures.toString(), "descriptors",
                DESCRIPTORS + "shared\tchr2\t10\t100\nshared\tchr2\t11\t101\n");
    }

    @Test void quantilesAreAcrossPeaksOfADescriptorAndUseOpenBounds() throws Exception {
        var rows = cohort(31, false);
        assertEquals(31, rows.size());
        for (var row : rows) {
            assertEquals("31", row.get("n"));
            assertEquals(.10, number(row, "q10"), 1e-15);
            assertEquals(.90, number(row, "q90"), 1e-15);
            int i = Integer.parseInt(row.get("tumor_id").substring(1));
            assertEquals(i > 3 && i < 27 ? "1" : "0", row.get("retained"));
        }
        assertEquals(23, metadata.get("retained_groups"));
        var interpolated = cohort(32, false).get(0);
        assertEquals(.10, number(interpolated, "q10"), 1e-15);
        assertEquals(.90, number(interpolated, "q90"), 1e-15);
    }

    @Test void insufficientOrMissingRatiosDoNotSilentlyChangeThePopulation() throws Exception {
        for (var row : cohort(30, false)) {
            assertEquals("N_LE_30", row.get("status"));
            assertEquals("NA", row.get("q10"));
            assertEquals("0", row.get("retained"));
        }
        for (var row : cohort(31, true)) {
            assertEquals("INCOMPLETE_RATIOS", row.get("status"));
            assertEquals("31", row.get("n"));
            assertEquals("NA", row.get("q90"));
            assertEquals("NA", row.get("retained"));
        }
    }

    @Test void rejectMalformedMutationsAndAmbiguousJoins() {
        for (String invalid : List.of(ONE.replace("chr2", "chrX"), ONE.replace("chr2", "chr02"),
                ONE.replace("\tchr2\t", "\tchr3\t"), ONE.replace("\t11\t", "\t10\t"),
                ONE.replace("\t11\t", "\t100\t"), ONE.replace("\t11\t", "\t12.5\t"),
                ONE.replace("\t4\t", "\t-1\t"), ONE.replace("\t4\t", "\tNA\t"),
                ONE.replace("\t1\n", "\tNaN\n"), ONE.replace("privateA", "NA")))
            assertThrows(IOException.class, () -> run(invalid));
        assertThrows(IOException.class, () -> run(ONE, "signatures", SIGNATURES + "A\t100.1\n"));
        assertThrows(IOException.class, () -> run(ONE, "signatures", SIGNATURES + "A\t0\nA\t1\n"));
        assertThrows(IOException.class, () -> run(ONE, "centromeres", CENTROMERES + "chr2\t5\t2\n"));
        assertThrows(IOException.class, () -> run(ONE, "descriptors",
                DESCRIPTORS + "A\tchr2\t10\t100\nB\tchr2\t10\t100\n"));
    }
}
