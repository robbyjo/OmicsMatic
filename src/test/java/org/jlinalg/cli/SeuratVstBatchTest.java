/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class SeuratVstBatchTest {
    private static final int GENES = 240;
    private static final String HEADER = "dataset\tfile\tgenes\tcells\n";
    private static final String FIRST = "Zeta\tZeta/matrix.mtx\tZeta/genes.tsv\tZeta/cells.tsv\n";
    private static final String LAST = "A2\tA2/matrix.mtx\tA2/genes.tsv\tA2/cells.tsv\n";
    @TempDir Path dir;
    private Path list;
    private int runs;

    @BeforeEach void inputs() throws IOException {
        Path base = Files.createDirectory(dir.resolve("raw counts"));
        matrix(base.resolve("Zeta"), 12, 1, false);
        matrix(base.resolve("A2"), 17, 3, false);
        list = Files.writeString(base.resolve("samples.tsv"), HEADER + FIRST + LAST);
    }

    private static void matrix(Path folder, int cells, int offset, boolean emptyCell) throws IOException {
        Files.createDirectories(folder);
        var genes = new StringBuilder();
        var barcodes = new StringBuilder();
        var entries = new StringBuilder();
        for (int g = 1; g <= GENES; g++) {
            // One sample-specific ID lets integration distinguish absent genes from unranked ones.
            String id = g == GENES ? "unique" + offset : "G" + g;
            genes.append(id).append("\tSymbol").append(g).append("\tGene Expression\n");
        }
        // A different implicit zero in every row, with sorted, unique coordinates in each cell.
        for (int c = 1; c <= cells; c++) {
            barcodes.append("cell").append(c).append('\n');
            for (int g = 1; g <= GENES; g++) {
                if ((g + c + offset) % cells == 0) continue;
                int count = 4 * g + (c * (g + offset) + offset) % 19 + 1;
                entries.append(g).append(' ').append(c).append(' ').append(count).append('\n');
            }
        }
        if (emptyCell) barcodes.append("empty\n");
        Files.writeString(folder.resolve("genes.tsv"), genes);
        Files.writeString(folder.resolve("cells.tsv"), barcodes);
        Files.writeString(folder.resolve("matrix.mtx"), "%%MatrixMarket matrix coordinate integer general\n"
                + GENES + " " + (cells + (emptyCell ? 1 : 0)) + " " + GENES * (cells - 1) + "\n" + entries);
    }

    private Path run(int expected, String op, String... options) throws IOException {
        Path out = dir.resolve("result " + ++runs);
        var args = new ArrayList<>(List.of("seurat-groups", op, "--out", out.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, JLinAlgCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        assertFalse(Files.exists(out.resolve("work")));
        if (expected != 0) {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(marker), log::toString);
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            assertFalse(Files.exists(out.resolve("samples")));
            try (var files = Files.walk(out)) {
                assertTrue(files.noneMatch(p -> p.toString().endsWith(".tsv")), "Partial output after " + marker);
            }
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        return out;
    }

    private Path batch(int expected, String version, String... options) throws IOException {
        var args = new ArrayList<>(List.of("--datasets", list.toString(), "--seurat-version", version));
        args.addAll(List.of(options));
        return run(expected, "vst-batch", args.toArray(String[]::new));
    }

    private Path single(String id, String... options) throws IOException {
        Path folder = list.resolveSibling(id);
        var args = new ArrayList<>(List.of("--matrix", folder.resolve("matrix.mtx").toString(),
                "--genes", folder.resolve("genes.tsv").toString(), "--cells", folder.resolve("cells.tsv").toString()));
        args.addAll(List.of(options));
        return run(0, "vst", args.toArray(String[]::new));
    }

    private static void same(Path first, Path second, String... files) throws IOException {
        for (String file : files)
            assertEquals(-1L, Files.mismatch(first.resolve(file), second.resolve(file)), file);
    }

    private void replayIntegration(Path batch, int take) throws IOException {
        Path rankings = batch.resolve("rankings.tsv");
        assertEquals(List.of("dataset\tstatistics", "Zeta\tsamples/Zeta/statistics.tsv",
                "A2\tsamples/A2/statistics.tsv"), Files.readAllLines(rankings));
        Path replay = run(0, "integration-features", "--datasets", rankings.toString(),
                "--nfeatures", Integer.toString(take));
        same(batch, replay, "features.tsv", "candidates.tsv");
    }

    @ParameterizedTest
    @ValueSource(strings={"5.1.0", "5.6.0"})
    void batchMatchesIndividualFitsAndReplayedIntegration(String version) throws IOException {
        Path batch = batch(0, version, "--nfeatures", "23", "--integration-features", "7",
                "--span", "0.5", "--clip", "1.4");
        for (String id : List.of("Zeta", "A2")) {
            Path one = single(id, "--seurat-version", version, "--nfeatures", "23", "--span", "0.5", "--clip", "1.4");
            Path sample = batch.resolve("samples").resolve(id);
            same(sample, one, "statistics.tsv", "features.tsv");
            assertEquals(GENES + 1, Files.readAllLines(sample.resolve("statistics.tsv")).size());
            assertEquals(24, Files.readAllLines(sample.resolve("features.tsv")).size());
        }
        assertEquals(8, Files.readAllLines(batch.resolve("features.tsv")).size());
        replayIntegration(batch, 7);
    }

    @Test void defaultSettingsUseAllAvailableFeaturesAndExcludeUnsharedIds() throws IOException {
        Path batch = batch(0, "5.6.0");
        for (String id : List.of("Zeta", "A2")) {
            Path one = single(id, "--nfeatures", "2000", "--span", "0.3", "--clip", "auto");
            same(batch.resolve("samples").resolve(id), one, "statistics.tsv", "features.tsv");
        }
        replayIntegration(batch, 2000);
        assertEquals(GENES, Files.readAllLines(batch.resolve("features.tsv")).size());
        var absent = Files.readAllLines(batch.resolve("candidates.tsv")).stream()
                .filter(row -> row.endsWith("\tNOT_SHARED")).map(row -> row.split("\t")[0]).toList();
        assertEquals(List.of("unique1", "unique3"), absent);
    }

    @Test void qcRetainedListIsDirectlyReusableAfterRemovingEmptyCells() throws IOException {
        Path original = batch(0, "5.1.0", "--nfeatures", "21", "--integration-features", "9");
        matrix(list.resolveSibling("A2"), 17, 3, true);
        Path qc = run(0, "qc", "--samples", list.toString(), "--spike-ins", "include",
                "--min-features", "1", "--min-counts", "1", "--max-counts", "1000000", "--max-percent-mt", "100");
        assertTrue(Files.readString(qc.resolve("cell-qc.tsv")).contains("A2\tempty\t0\t0\tNA\tfalse"));
        list = qc.resolve("retained.tsv");
        Path filtered = batch(0, "5.1.0", "--nfeatures", "21", "--integration-features", "9");
        same(original, filtered, "features.tsv", "candidates.tsv", "rankings.tsv");
        for (String sample : List.of("samples/Zeta", "samples/A2"))
            same(original.resolve(sample), filtered.resolve(sample), "statistics.tsv", "features.tsv");
    }

    @Test void lateMalformedCountsDoNotPublishTheFirstSample() throws IOException {
        Path matrix = list.resolveSibling("A2/matrix.mtx");
        String data = Files.readString(matrix);
        Files.writeString(matrix, data.substring(0, data.lastIndexOf(' ') + 1) + "-1\n");
        batch(2, "5.6.0");
        var rows = new ArrayList<>(data.lines().toList());
        Collections.swap(rows, 2, 3);
        Files.write(matrix, rows);
        batch(2, "5.6.0");
    }

    @Test void requiresTwoDistinctPortableDatasetIdsAndDifferentMatrixPaths() throws IOException {
        for (String rows : List.of(FIRST, FIRST + LAST.replace("A2\t", "Zeta\t"),
                FIRST + LAST.replace("A2\t", "zeta\t"), FIRST + LAST.replace("A2\t", "../escape\t"),
                FIRST + FIRST.replace("Zeta\t", "A2\t").replace("Zeta/matrix.mtx", "Zeta/./matrix.mtx"))) {
            Files.writeString(list, HEADER + rows);
            batch(2, "5.6.0");
        }
    }

    @Test void missingSampleOrRequestedRscriptSkipsTheEntireBatch() throws IOException {
        batch(3, "5.1.0", "--rscript", dir.resolve("absent Rscript.exe").toString(), "--timeout", "5");
        Files.writeString(list, HEADER + FIRST + LAST.replace("A2/matrix.mtx", "absent.mtx"));
        batch(3, "5.6.0");
    }

    @Test void requiresARecognizedProfileAndChecksBatchOptions() throws IOException {
        run(2, "vst-batch", "--datasets", list.toString());
        batch(2, "5.2.0");
        batch(2, "5.6.0", "--timeout", "1");
        batch(2, "5.6.0", "--nfeatures", "0");
        batch(2, "5.1.0", "--integration-features", "0");
    }
}
