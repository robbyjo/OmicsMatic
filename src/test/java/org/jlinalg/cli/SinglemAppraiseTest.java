/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class SinglemAppraiseTest {
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();
    private static final String MARKERS = "marker\tdomain\n";
    private static final String PANEL = "a\td__Archaea\nb\td__Bacteria\n";
    private static final String COUNTS = "sample\tmarker\ttaxonomy\tcoverage\tstatus\n";
    private static final String HEADER = "sample\tdomain\tnum_binned\tnum_not_found\tpercent_binned\n";
    private static final String EMPTY = "total\td__Archaea\t0\t0\t0.0\naverage\td__Archaea\tnan\tnan\tnan\n"
            + "total\td__Bacteria\t0\t0\t0.0\naverage\td__Bacteria\tnan\tnan\tnan\n";

    private long check(String panel, String rows) throws IOException {
        return SinglemAppraise.calculate(Files.writeString(dir.resolve("markers"), MARKERS + panel),
                Files.writeString(dir.resolve("counts"), COUNTS + rows), dir, warnings);
    }

    private String read(String filename) throws IOException {
        return Files.readString(dir.resolve(filename));
    }

    @Test void filtersBeforeOrderingAndAveragesPercentagesOverNonzeroSamplesOnly() throws IOException {
        String rows = "N\ta\tRoot; d__Archaea\t2\tnot_found\n"
                + "M\tb\tRoot; d__Bacteria\t1.0\tnot_found\n"
                + "M\ta\tRoot; d__Bacteria\t15\tbinned\n"
                + "ignored\ta\tRoot; d__Eukaryota\t4\tbinned\n"
                + "ignored\ta\tRoot\t3\tbinned\n"
                + "ignored\ta\tRoot; \t7\tnot_found\n"
                + "ignored\tb\t\t8\tbinned\n"
                + "Z\ta\tRoot; d__Archaea; p__X\t3.5\tbinned\n"
                + "M\ta\tRoot; d__Archaea\t1.25\tbinned\n"
                + "M\ta\tRoot; d__Archaea\t1.25\tbinned\n"
                + "M\ta\tRoot; d__Archaea\t1\tnot_found\n"
                + "Z\tc\tRoot; d__Bacteria\t3\tbinned\n"
                + "Z\tc\tRoot; d__Bacteria\t1\tnot_found\n";
        assertEquals(3, check(PANEL + "c\td__Bacteria\n", rows));
        assertEquals(HEADER
                + "Z\td__Archaea\t4\t0\t100.0\nZ\td__Bacteria\t2\t0\t100.0\n"
                + "M\td__Archaea\t2\t1\t66.7\nM\td__Bacteria\t0\t0\t0.0\n"
                + "N\td__Archaea\t0\t2\t0.0\nN\td__Bacteria\t0\t0\t0.0\n"
                + "total\td__Archaea\t6\t3\t66.7\naverage\td__Archaea\t2.0\t1.0\t55.6\n"
                + "total\td__Bacteria\t2\t0\t100.0\naverage\td__Bacteria\t0.7\t0.0\t100.0\n", read("appraisal.tsv"));
        assertEquals("metric\tvalue\nmarkers\t3\nmarker_domain_pairs\t3\narchaea_markers\t1\nbacteria_markers\t2\n"
                + "input_rows\t13\nunclassified_rows\t3\noff_target_rows\t2\nretained_rows\t8\nbinned_rows\t4\n"
                + "not_found_rows\t4\nsamples\t3\npositive_samples\t3\nzero_denominators\t2\n"
                + "archaea_percent_samples\t3\nbacteria_percent_samples\t1\n", read("summary.tsv"));
        assertEquals(3, warnings.size());
        for (String word : List.of("unclassified", "off-target", "zero denominators"))
            assertTrue(warnings.stream().anyMatch(s -> s.contains(word)));
    }

    @Test void roundsPercentToNearestEvenAndUsesUnroundedFractionsForMean() throws IOException {
        assertEquals(2, check("m\td__Archaea\nm\td__Bacteria\n",
                "One\tm\tRoot; d__Archaea\t1\tbinned\nOne\tm\tRoot; d__Archaea\t15\tnot_found\n"
                + "Two\tm\tRoot; d__Archaea\t1\tbinned\nTwo\tm\tRoot; d__Archaea\t7\tnot_found\n"
                + "One\tm\tRoot; d__Bacteria\t3\tbinned\nOne\tm\tRoot; d__Bacteria\t13\tnot_found\n"
                + "Two\tm\tRoot; d__Bacteria\t1\tnot_found\n"));
        assertEquals(HEADER
                + "One\td__Archaea\t1\t15\t6.2\nOne\td__Bacteria\t3\t13\t18.8\n"
                + "Two\td__Archaea\t1\t7\t12.5\nTwo\td__Bacteria\t0\t1\t0.0\n"
                + "total\td__Archaea\t2\t22\t8.3\naverage\td__Archaea\t1.0\t11.0\t9.4\n"
                + "total\td__Bacteria\t3\t14\t17.6\naverage\td__Bacteria\t1.5\t7.0\t9.4\n", read("appraisal.tsv"));
        assertTrue(warnings.isEmpty());
    }

    @Test void trimsEachCategorySeparatelyAndCountsAbsentMarkersAsZeros() throws IOException {
        var panel = new StringBuilder("a\td__Archaea\n");
        var rows = new StringBuilder();
        for (int i = 0; i < 10; i++) {
            panel.append("m").append(i).append("\td__Bacteria\n");
            if (i > 0) rows.append("S\tm").append(i).append("\tRoot; d__Bacteria\t")
                    .append(i == 9 ? 900 : i).append("\tbinned\n");
        }
        rows.append("S\tm0\tRoot; d__Bacteria\t200\tnot_found\n");
        assertEquals(1, check(panel.toString(), rows.toString()));
        assertTrue(read("appraisal.tsv").contains("S\td__Bacteria\t4\t0\t100.0\n"));
    }

    @Test void usesNumpyEightLaneReductionAndFirstMarkerAppearance() throws IOException {
        var panel = new StringBuilder("first\td__Archaea\n");
        var rows = new StringBuilder("S\tfirst\tRoot; d__Bacteria\t1e16\tbinned\n");
        for (int i = 1; i < 8; i++) {
            panel.append("m").append(i).append("\td__Bacteria\n");
            rows.append("S\tm").append(i).append("\tRoot; d__Bacteria\t1\tbinned\n");
        }
        panel.append("first\td__Bacteria\n");
        assertEquals(1, check(panel.toString(), rows.toString()));
        assertTrue(read("appraisal.tsv").contains("S\td__Bacteria\t1250000000000001\t0\t100.0\n"));
    }

    @Test void handlesRecursiveTrimmedMean() throws IOException {
        var panel = new StringBuilder("a\td__Archaea\n");
        var rows = new StringBuilder();
        for (int i = 0; i < 165; i++) {
            panel.append("m").append(i).append("\td__Bacteria\n");
            rows.append("S\tm").append(i).append("\tRoot; d__Bacteria\t").append(i).append("\tnot_found\n");
        }
        assertEquals(1, check(panel.toString(), rows.toString()));
        assertTrue(read("appraisal.tsv").contains("S\td__Bacteria\t0\t82\t0.0\n"));
    }

    @ParameterizedTest @ValueSource(strings = {"", "S\ta\tRoot\t1\tbinned\n", "S\tb\tRoot; d__Archaea\t3\tbinned\n"})
    void noEligibleSamplesMeansEmptyAverages(String rows) throws IOException {
        assertEquals(0, check(PANEL, rows));
        assertEquals(HEADER + EMPTY, read("appraisal.tsv"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("NO_RESULT")));
    }

    @Test void retainsEligibleZeroSampleAndReportsUndefinedAveragePercentages() throws IOException {
        assertEquals(0, check(PANEL, "S\ta\tRoot; d__Archaea\t0.5\tbinned\nS\ta\tRoot; d__Archaea\t0.5\tnot_found\n"));
        assertEquals(HEADER + "S\td__Archaea\t0\t0\t0.0\nS\td__Bacteria\t0\t0\t0.0\n"
                + "total\td__Archaea\t0\t0\t0.0\naverage\td__Archaea\t0.0\t0.0\tnan\n"
                + "total\td__Bacteria\t0\t0\t0.0\naverage\td__Bacteria\t0.0\t0.0\tnan\n", read("appraisal.tsv"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("NO_RESULT")));
    }

    private Path gzip(String name, String body) throws IOException {
        Path path = dir.resolve(name);
        try (var zip = new GZIPOutputStream(Files.newOutputStream(path))) {
            zip.write(body.replace("\n", "\r\n").getBytes(UTF_8));
        }
        return path;
    }

    @Test void readsGzipAndPreservesSampleNamesAndOrderForUnbinnedOnly() throws IOException {
        Path markers = gzip("marker.tsv.gz", MARKERS + PANEL);
        Path counts = gzip("counts.tsv.gz", COUNTS
                + "Ü 2\tb\tRoot; d__Bacteria\t.65e1\tnot_found\n"
                + "A\tb\tRoot; d__Bacteria\t4.5\tnot_found\n");
        assertEquals(2, SinglemAppraise.calculate(markers, counts, dir, warnings));
        assertTrue(read("appraisal.tsv").startsWith(HEADER
                + "Ü 2\td__Archaea\t0\t0\t0.0\nÜ 2\td__Bacteria\t0\t6\t0.0\nA\t"));
    }

    @ParameterizedTest @ValueSource(strings = {"", "a\td__Archaea\n", "a\td__Bacteria\n", PANEL + "b\td__Bacteria\n",
            PANEL + "c\td__Fungi\n", PANEL + "\td__Archaea\n", PANEL + "z\tArchaea\n", PANEL + " x\td__Bacteria\n"})
    void rejectsInvalidOrIncompletePanels(String panel) {
        assertThrows(IOException.class, () -> check(panel, ""));
    }

    @ParameterizedTest @ValueSource(strings = {"NaN", "Infinity", "-1", "1e999", "0x1.0p1", "2.4f", "", " 1", "1e"})
    void rejectsInvalidCoverageEvenForRootOnlyRows(String value) {
        assertThrows(IOException.class, () -> check(PANEL, "S\ta\tRoot\t" + value + "\tbinned\n"));
    }

    @ParameterizedTest @ValueSource(strings = {"total", "average", " S", "S ", "S\u0000", "S\ufffd", ""})
    void rejectsInvalidOrReservedNames(String sample) {
        assertThrows(IOException.class, () -> check(PANEL, sample + "\ta\tRoot; d__Archaea\t1\tbinned\n"));
    }

    @ParameterizedTest @ValueSource(strings = {"S\tbad\t\t1\tbinned", "S\tb\tRoot; Bacteria\t1\tbinned",
            "S\tb\tRoot;d__Bacteria\t1\tbinned", "S\ta\td__Archaea\t2\tnot_found",
            "S\ta\tRoot\t1\tunknown", "S\ta\tRoot\t1", "S\tb\tRoot\t1\tbinned\tmore", ""})
    void rejectsMalformedRows(String row) {
        assertThrows(IOException.class, () -> check(PANEL, row + "\n"));
    }

    @Test void rejectsMarkerCoverageOverflow() {
        assertThrows(IOException.class, () -> check(PANEL, "S\ta\tRoot; d__Archaea\t1e308\tbinned\n".repeat(2)));
    }

    @Test void rejectsHeaderMismatch() throws IOException {
        Path marker = Files.writeString(dir.resolve("markers"), MARKERS + PANEL);
        Path counts = Files.writeString(dir.resolve("counts"), "marker\tsample\ttaxonomy\tcoverage\tstatus\n");
        assertThrows(IOException.class, () -> SinglemAppraise.calculate(marker, counts, dir, warnings));
        Files.writeString(marker, "domain\tmarker\n");
        Files.writeString(counts, COUNTS);
        assertThrows(IOException.class, () -> SinglemAppraise.calculate(marker, counts, dir, warnings));
    }
}
