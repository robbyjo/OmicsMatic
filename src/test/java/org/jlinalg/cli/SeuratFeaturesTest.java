/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class SeuratFeaturesTest {
    @TempDir Path dir;

    private Path run(int expected, String operation, String... options) throws IOException {
        Path output = dir.resolve("result " + UUID.randomUUID());
        var args = new ArrayList<>(List.of("seurat-groups", operation, "--out", output.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, JLinAlgCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        assertFalse(Files.exists(output.resolve("work")));
        for (String name : List.of("features.tsv", operation.equals("vst") ? "statistics.tsv" : "candidates.tsv"))
            assertEquals(expected == 0, Files.isRegularFile(output.resolve(name)), name);
        if (expected != 0) {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(marker));
            assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(marker));
        }
        return output;
    }

    private Path vst(int expected, boolean mixed, String... options) throws IOException {
        var matrix = new StringBuilder("%%MatrixMarket matrix coordinate integer general\n60 10 541\n");
        var genes = new StringBuilder();
        var cells = new StringBuilder();
        for (int c = 1; c <= 10; c++) cells.append("cell").append(c).append('\n');
        for (int g = 1; g <= 60; g++) {
            genes.append("G").append(g).append("\tSymbol").append(g).append('\t')
                    .append(mixed && g == 60 ? "Antibody Capture" : "Gene Expression").append('\n');
            for (int c = 9; c >= 1; c--)
                matrix.append(g).append(' ').append(c).append(' ').append(g + c - 1).append('\n');
        }
        matrix.append("60 1 1\n");
        var args = new ArrayList<>(List.of("--matrix", Files.writeString(dir.resolve("raw.mtx"), matrix).toString(),
                "--genes", Files.writeString(dir.resolve("features.tsv"), genes).toString(),
                "--cells", Files.writeString(dir.resolve("barcodes.tsv"), cells).toString()));
        args.addAll(List.of(options));
        return run(expected, "vst", args.toArray(String[]::new));
    }

    @Test void sparseCountsIncludeImplicitZerosAndSumDuplicateCoordinates() throws Exception {
        Path output = vst(0, false, "--nfeatures", "8", "--span", "0.5", "--clip", "1.5");
        var stats = Files.readAllLines(output.resolve("statistics.tsv"));
        assertEquals(61, stats.size());
        assertEquals("feature\tmean\tvariance\tvariance_expected\tvariance_standardized\trank", stats.get(0));
        assertEquals(4.5, Double.parseDouble(stats.get(1).split("\t")[1]));
        assertEquals(55.0 / 6, Double.parseDouble(stats.get(1).split("\t")[2]), 1e-12);
        assertEquals(57.7, Double.parseDouble(stats.get(60).split("\t")[1]), 1e-12);
        var selected = Files.readAllLines(output.resolve("features.tsv"));
        assertEquals(9, selected.size());
        int ranked = 0;
        for (int i = 1; i <= 60; i++) {
            String[] fields = stats.get(i).split("\t");
            assertEquals("G" + i, fields[0]);
            assertTrue(Double.parseDouble(fields[3]) > 0);
            if (!fields[5].equals("NA")) {
                assertEquals(fields[0] + "\t" + fields[5], selected.get(Integer.parseInt(fields[5])));
                ranked++;
            }
        }
        assertEquals(8, ranked);
        String warnings = Files.readString(output.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("Duplicate coordinates"));
        assertTrue(warnings.contains("empty cells"));
        assertFalse(Files.exists(output.resolve("canonical")));
    }

    @Test void explicitRnaSelectionRequiredForMixedModalities() throws Exception {
        vst(2, true);
        Path output = vst(0, true, "--feature-type", "Gene Expression", "--nfeatures", "5");
        var stats = Files.readAllLines(output.resolve("statistics.tsv"));
        assertEquals(60, stats.size());
        assertTrue(stats.get(59).startsWith("G59\t"));
    }

    @Test void invalidSpanAndClipFailWithoutProducts() throws Exception {
        vst(2, false, "--span", "1.2");
        vst(2, false, "--clip", "0");
        Path ids = dir.resolve("genes-only.tsv");
        Files.write(ids, Files.readAllLines(dir.resolve("features.tsv")).stream()
                .map(s -> s.substring(0, s.indexOf('\t'))).toList());
        run(2, "vst", "--matrix", dir.resolve("raw.mtx").toString(), "--genes", ids.toString(),
                "--cells", dir.resolve("barcodes.tsv").toString(), "--feature-type", "Gene Expression");
    }

    @Test void missingRequestedRuntimeSkipsWithoutNativeFallback() throws Exception {
        vst(3, false, "--rscript", dir.resolve("missing Rscript.exe").toString());
    }

    private Path integrate(int expected, String left, String right) throws IOException {
        Files.writeString(dir.resolve("A file.tsv"), "feature\trank\n" + left);
        Files.writeString(dir.resolve("B file.tsv"), "feature\trank\n" + right);
        Path list = Files.writeString(dir.resolve("datasets.tsv"),
                "dataset\tstatistics\none\tA file.tsv\ntwo\tB file.tsv\n");
        return run(expected, "integration-features", "--datasets", list.toString(), "--nfeatures", "2");
    }

    @Test void measuredButUnrankedRowsRemainEligibleForCutoffTies() throws Exception {
        Path output = integrate(0, "z\t1\nA\tNA\nboth\t2\nabsent\t3\n", "A\t1\nboth\t2\nz\tNA\n");
        assertEquals(List.of("feature\trank", "both\t1", "A\t2"), Files.readAllLines(output.resolve("features.tsv")));
        assertEquals(List.of("feature\tmeasured\tvariable\tmedian_rank\trank\tstatus",
                "both\t2\t2\t2.0\t1\tSELECTED", "A\t2\t1\t1.0\t2\tSELECTED",
                "z\t2\t1\t1.0\tNA\tBELOW_CUTOFF", "absent\t1\t1\t3.0\tNA\tNOT_SHARED"),
                Files.readAllLines(output.resolve("candidates.tsv")));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("absent"));
    }

    @Test void duplicateIdentifiersAndIncompleteRankSequencesFail() throws Exception {
        integrate(2, "A\t1\nA\t2\n", "A\t1\n");
        integrate(2, "A\t2\nB\tNA\n", "A\t1\n");
        integrate(2, "A\t1\nB\t1\n", "A\t1\n");
    }
}
