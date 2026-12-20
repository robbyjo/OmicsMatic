/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class LoupeExportTest {
    private static final String FIRST = "TACGTACGTACGTACG-1";
    private static final String SECOND = "ACGTACGTACGTACGT-1";
    private static final String THIRD = "GTACGTACGTACGTAC-1";
    private static final String CELLS = FIRST + "\n" + SECOND + "\n" + THIRD + "\n";
    private static final String GENES = "g2\tCD3D\ng1\tALB\n";
    private static final String HEAD = "%%MatrixMarket matrix coordinate integer general";
    private static final String INPUT = HEAD + "\n% deliberately unsorted\n2 3 4\n2 3 5\n1 1 2\n2 2 6\n2 1 7\n";
    private static final String CLUSTERS = "barcode\tlineage\tcluster\n"
            + THIRD + "\tHepatocyte\t2\n" + FIRST + "\tT cell\t1\n" + SECOND + "\tHepatocyte\t3\n";
    private static final String PROJECTIONS = "barcode\tUMAP_1\tUMAP_2\n"
            + SECOND + "\t0\t-5\n" + THIRD + "\t1.5\t2\n" + FIRST + "\t-3\t4.75\n";

    @TempDir Path dir;
    private Path matrix, features, barcodes;
    private int sequence;

    @BeforeEach void inputs() throws IOException {
        matrix = Files.writeString(dir.resolve("matrix.mtx"), INPUT);
        features = Files.writeString(dir.resolve("features.tsv"), GENES);
        barcodes = Files.writeString(dir.resolve("barcodes.tsv"), CELLS);
    }

    private void run(int expected, Path out, String... args) {
        var argv = new ArrayList<>(List.of(args));
        argv.addAll(List.of("--out", out.toString()));
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, LoupeToolsCli.run(argv.toArray(String[]::new), console, console),
                    () -> argv + "\n" + log);
        }
        if (expected != 0) assertTrue(log.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"), log::toString);
    }

    private Path check(int expected, String... args) throws IOException {
        Path out = dir.resolve("result-" + (++sequence));
        run(expected, out, args);
        String status = Files.readString(out.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":" + expected), status);
        if (expected != 0) {
            assertTrue(status.contains(expected == 3 ? "skipped" : "failed"), status);
            String warnings = Files.readString(out.resolve("WARNINGS.md"));
            assertTrue(warnings.contains(expected == 3 ? "SKIP3" : "FAIL2"), warnings);
            try (var files = Files.list(out)) {
                assertEquals(List.of("WARNINGS.md", "analysis-status.json", "manifest.yaml"),
                        files.map(path -> path.getFileName().toString()).sorted().toList());
            }
        }
        return out;
    }

    private String[] prepareArgs(String... extra) {
        var args = new ArrayList<>(List.of("prepare", "--matrix", matrix.toString(),
                "--features", features.toString(), "--barcodes", barcodes.toString()));
        args.addAll(List.of(extra));
        return args.toArray(String[]::new);
    }

    private void checkCounts(Path out) throws IOException {
        var rows = Files.readAllLines(out.resolve("matrix.mtx"));
        assertEquals(HEAD, rows.get(0));
        var entries = rows.stream().skip(1).map(String::strip)
                .filter(s -> !s.isEmpty() && !s.startsWith("%"))
                .map(s -> s.replaceAll("\\s+", " ")).toList();
        assertEquals("2 3 4", entries.get(0));
        assertEquals(List.of("1 1 2", "2 1 7", "2 2 6", "2 3 5"), entries.stream().skip(1).sorted().toList());
        assertEquals(CELLS.lines().toList(), Files.readAllLines(out.resolve("barcodes.tsv")));
        assertEquals(List.of("barcode\tcounts\tdetected", FIRST + "\t9\t2", SECOND + "\t6\t1", THIRD + "\t5\t1"),
                Files.readAllLines(out.resolve("cell-totals.tsv")));
    }

    @Test void prepareUsesOnlyJavaAndPreservesMatrixIndicesAndOriginalLabels() throws IOException {
        Files.writeString(features, GENES.replace("\n", "\tGene Expression\n"));
        Path out = check(0, prepareArgs());
        checkCounts(out);
        assertEquals(GENES.lines().toList(), Files.readAllLines(out.resolve("features.tsv")));
        assertFalse(Files.exists(out.resolve("clusters.tsv")));
        assertFalse(Files.exists(out.resolve("projections.tsv")));
    }

    @Test void wholeRealValuesBecomeIntegerCountsAndDuplicateNamesRemainDistinctById() throws IOException {
        Files.writeString(matrix, INPUT.replace("integer", "real").replace("2 3 5", "2 3 5.00")
                .replace("2 1 7", "2 1 7e0"));
        String shared = GENES.replace("ALB", "CD3D");
        Files.writeString(features, shared);
        Path out = check(0, prepareArgs());
        checkCounts(out);
        assertEquals(shared.lines().toList(), Files.readAllLines(out.resolve("features.tsv")));
        String warning = Files.readString(out.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT);
        assertTrue(warning.contains("name") && (warning.contains("duplicat") || warning.contains("repeat")), warning);
    }

    @Test void individualCountsFitTheSparseMatrixAndTotalsUseLongArithmetic() throws IOException {
        Files.writeString(matrix, INPUT.replace("2 1 7", "2 1 2147483647"));
        Path out = check(0, prepareArgs());
        assertEquals(FIRST + "\t2147483649\t2", Files.readAllLines(out.resolve("cell-totals.tsv")).get(1));
        Files.writeString(matrix, INPUT.replace("2 1 7", "2 1 2147483648"));
        check(2, prepareArgs());
    }

    @Test void optionalTablesJoinByExactBarcodeAndReturnToMatrixColumnOrder() throws IOException {
        Path groups = Files.writeString(dir.resolve("groups.tsv"), CLUSTERS);
        Path coords = Files.writeString(dir.resolve("coords.tsv"), PROJECTIONS);
        Path out = check(0, prepareArgs("--clusters", groups.toString(), "--projections", coords.toString()));
        checkCounts(out);
        assertEquals(List.of("barcode\tlineage\tcluster", FIRST + "\tT cell\t1", SECOND + "\tHepatocyte\t3",
                THIRD + "\tHepatocyte\t2"), Files.readAllLines(out.resolve("clusters.tsv")));
        var projected = Files.readAllLines(out.resolve("projections.tsv"));
        assertEquals(4, projected.size());
        assertEquals("barcode\tUMAP_1\tUMAP_2", projected.get(0));
        double[][] expected = {{-3, 4.75}, {0, -5}, {1.5, 2}};
        for (int i = 0; i < expected.length; i++) {
            String[] row = projected.get(i + 1).split("\t", -1);
            assertEquals(3, row.length);
            assertEquals(List.of(FIRST, SECOND, THIRD).get(i), row[0]);
            assertEquals(expected[i][0], Double.parseDouble(row[1]), 0);
            assertEquals(expected[i][1], Double.parseDouble(row[2]), 0);
        }
    }

    @Test void rejectsWrongMatrixKindDimensionsAndCoordinateCounts() throws IOException {
        for (String malformed : List.of(INPUT.replace("general", "symmetric"), INPUT.replace("integer", "pattern"),
                INPUT.replace("coordinate", "array"), INPUT.replace("2 3 4", "3 3 4"),
                INPUT.replace("2 3 4", "2 4 4"), INPUT.replace("2 3 4", "2 3 5"),
                INPUT.replace("2 3 4", "2 3 3"), INPUT.replace("1 1 2", "0 1 2"),
                INPUT.replace("1 1 2", "3 1 2"), INPUT.replace("1 1 2", "1 4 2"),
                INPUT.replace("1 1 2", "1 1 2 9"), INPUT.replace("2 1 7", "2 3 7"))) {
            Files.writeString(matrix, malformed);
            check(2, prepareArgs());
        }
    }

    @Test void rejectsNonpositiveInvalidAndFractionalValuesWithoutRoundingThem() throws IOException {
        for (String value : List.of("0", "-1", "NA", "NaN", "Infinity", "1.5", "1.00000000000000000001", "1e50")) {
            Files.writeString(matrix, INPUT.replace("integer", "real").replace("2 1 7", "2 1 " + value));
            check(2, prepareArgs());
        }
        Files.writeString(matrix, INPUT.replace("2 1 7", "2 1 3.5"));
        check(2, prepareArgs());
    }

    @Test void rejectsDuplicateFeatureIdsMixedModalitiesAndMalformedBarcodes() throws IOException {
        for (String malformed : List.of(GENES.replace("g1", "g2"), "g2\tCD3D\tGene Expression\ng1\tALB\tAntibody Capture\n",
                "g2\tCD3D\ng1\n", GENES.replace("g1\tALB", "\tALB"))) {
            Files.writeString(features, malformed);
            check(2, prepareArgs());
        }
        Files.writeString(features, GENES);
        for (String malformed : List.of(CELLS.replace(THIRD, FIRST), CELLS.replace(THIRD, THIRD + "\textra"),
                CELLS.replace(SECOND, ""))) {
            Files.writeString(barcodes, malformed);
            check(2, prepareArgs());
        }
    }

    @Test void rejectsIncompleteDuplicateOrUnmatchedMetadataAndBrokenProjectionPairs() throws IOException {
        Path meta = dir.resolve("meta.tsv");
        for (String malformed : List.of(CLUSTERS.replace("barcode", "cell"), CLUSTERS.replace(SECOND, THIRD),
                CLUSTERS.replace(SECOND, SECOND.replace("-1", "-2")), CLUSTERS.substring(0, CLUSTERS.lastIndexOf(SECOND)))) {
            Files.writeString(meta, malformed);
            check(2, prepareArgs("--clusters", meta.toString()));
        }
        for (String malformed : List.of(PROJECTIONS.replace("UMAP_2", "TSNE_2"), PROJECTIONS.replace("4.75", "NaN"),
                PROJECTIONS.replace(THIRD, FIRST), PROJECTIONS.replace("\tUMAP_2", "")
                        .replace("\t-5\n", "\n").replace("\t2\n", "\n").replace("\t4.75\n", "\n"))) {
            Files.writeString(meta, malformed);
            check(2, prepareArgs("--projections", meta.toString()));
        }
    }

    @Test void unavailableInputsSkipAndNeverPublishPartialProducts() throws IOException {
        Path missing = dir.resolve("missing.tsv");
        check(3, prepareArgs("--projections", missing.toString()));
        matrix = missing;
        check(3, prepareArgs());
    }

    @Test void seuratExportSkipsWithoutUserLicenseAndPrivateRuntime() throws IOException {
        Path rds = Files.writeString(dir.resolve("trusted.rds"), "synthetic placeholder");
        check(3, "export", "--seurat", rds.toString());
        check(3, "export", "--seurat", rds.toString(), "--licensed", "yes");
        check(3, "export", "--seurat", rds.toString(), "--licensed", "yes",
                "--rscript", dir.resolve("missing-Rscript").toString());
    }

    @Test void refusesToOverwriteAnExistingDestination() throws IOException {
        Path out = Files.createDirectory(dir.resolve("previous"));
        Path protectedFile = Files.writeString(out.resolve("matrix.mtx"), "unique previous result");
        run(2, out, prepareArgs());
        assertEquals("unique previous result", Files.readString(protectedFile));
        try (var files = Files.list(out)) {
            assertEquals(List.of(protectedFile), files.toList());
        }
    }

    @Test void packagedPrivacyFlagsAreConsumedForBothOperations() throws IOException {
        Path output=dir.resolve("private-output");
        var messages=new ByteArrayOutputStream();
        var stream=new PrintStream(messages);
        assertEquals(0,JLinAlgCli.run(new String[]{"loupe-tools","prepare","--matrix",matrix.toString(),
                "--features",features.toString(),"--barcodes",barcodes.toString(),"--out",output.toString(),
                "--no-config","--no-log"},stream,stream),messages::toString);
        assertTrue(Files.isRegularFile(output.resolve("matrix.mtx")));
        assertEquals(3,JLinAlgCli.run(new String[]{"loupe-tools","export","--seurat","missing.rds",
                "--out",dir.resolve("skipped").toString(),"--no-config","--no-log"},stream,stream),messages::toString);
        assertTrue(messages.toString().contains("SKIP3"));
        try (var paths=Files.walk(dir)) {
            assertFalse(paths.anyMatch(p -> p.getFileName().toString().endsWith(".log")));
        }
    }
}
