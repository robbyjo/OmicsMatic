/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GctaNativePcaTest {
    @TempDir Path temp;
    private static final String IDS = "Z\tshared\nA\tshared\nA\t03\n";
    private static final String VALUES = "worker/result.eigenval";
    private static final String VECTORS = "worker/result.eigenvec";

    @Test void fullSignedSpectrumAndRequestedColumnsKeepCompositeIdOrder() throws Exception {
        // The first block has eigenvalues 3 and -1. The last diagonal is 2.
        var request = prepare(1, 2, 1, 0, 0, 2);
        run(0, request);
        assertArrayEquals(new double[]{3, 2, -1}, eigenvalues(), 1e-12);
        double[][] v = eigenvectors();
        assertEquals(Math.sqrt(.5), Math.abs(v[0][0]), 2e-6);
        assertEquals(v[0][0], v[1][0], 2e-6);
        assertEquals(0, v[2][0], 2e-6);
        assertEquals(0, v[0][1], 2e-6);
        assertEquals(0, v[1][1], 2e-6);
        assertEquals(1, Math.abs(v[2][1]), 2e-6);
        verify(0);
    }

    @Test void tiedLeadingPairSpansTheExpectedPlaneRegardlessOfBasis() throws Exception {
        run(0, prepare(2, 1, 2, 0, 0, 3));
        assertArrayEquals(new double[]{3, 3, 1}, eigenvalues(), 1e-12);
        double[][] v = eigenvectors();
        double[][] projector = {{.5, .5, 0}, {.5, .5, 0}, {0, 0, 1}};
        for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++)
            assertEquals(projector[i][j], v[i][0]*v[j][0] + v[i][1]*v[j][1], 2e-6);
        verify(0);
    }

    @Test void replayUsesCapturedMatrixAndVerificationRecomputesUnexportedComponent() throws Exception {
        run(0, prepare(3, 0, 2, 0, 0, -1));
        Path parent = temp.resolve("fit"), child = temp.resolve("replayed");
        String seal = FollowupSupport.hash(parent.resolve("capture-files.json"));
        Files.delete(temp.resolve("matrix.grm.bin"));
        var replay = new LinkedHashMap<String,Object>();
        replay.put("schema_version", 1);
        replay.put("mode", "REPLAY");
        replay.put("analysis", parent.toString());
        replay.put("out", child.toString());
        run(0, replay);
        assertEquals(seal, FollowupSupport.hash(parent.resolve("capture-files.json")));
        for (String file : List.of(VALUES, VECTORS))
            assertEquals(-1L, Files.mismatch(parent.resolve(file), child.resolve(file)));
        verify(0);

        // Keep descending order, both exported eigenpairs, the derived record and seal consistent.
        Files.writeString(parent.resolve(VALUES), "3.0\n2.0\n-2.0\n");
        Path path = parent.resolve("model-objects.json");
        var objects = new LinkedHashMap<>(SeuratDifferentialContracts.read(path));
        objects.put("eigenvalues", List.of(3.0, 2.0, -2.0));
        Files.write(path, RsemJson.bytes(objects));
        GctaWorkflowCli.seal(parent);
        verify(2);
        replay.put("out", temp.resolve("refused").toString());
        run(2, replay);
        assertFalse(Files.exists(temp.resolve("refused")));
    }

    @Test void unavailableMatrixIsSkippedAndNeverAdmitted() throws Exception {
        var request = prepare(3, 0, 2, 0, 0, 1);
        Files.delete(temp.resolve("matrix.grm.bin"));
        assertTrue(run(3, request).contains("matrix.grm.bin"));
        assertTrue(Files.exists(temp.resolve("fit/inputs/grm0.grm.id")));
        assertEquals(false, SeuratDifferentialContracts.read(temp.resolve("fit/analysis-status.json")).get("results_admitted"));
    }

    @Test void rejectsDuplicateIdentityAndIncompleteTriangle() throws Exception {
        var request = prepare(3, 0, 2, 0, 0, 1);
        Files.writeString(temp.resolve("matrix.grm.id"), "A\tshared\nA\tshared\nA\t03\n");
        assertTrue(run(2, request).contains("Duplicate GRM identity"));
        request = prepare(3, 0, 2, 0, 0);
        request.put("out", "short");
        run(2, request);
        assertFalse(Files.exists(temp.resolve("short").resolve(VECTORS)));
    }

    @Test void denseCapacityLimitsAreCheckedBeforeExportAndRuntimeOverrideIsRejected() throws Exception {
        var request = prepare(3, 0, 2, 0, 0, 1);
        for (String limit : List.of("maximum_native_cells", "maximum_work")) {
            request.put("out", limit);
            request.put(limit, limit.equals("maximum_work") ? 26 : 8);
            assertTrue(run(2, request).contains(limit));
            assertFalse(Files.exists(temp.resolve(limit).resolve(VALUES)));
            request.remove(limit);
        }
        request.put("out", "override");
        request.put("runtime", "unused.exe");
        run(2, request);
        assertFalse(Files.exists(temp.resolve("override")));
    }

    @Test void defaultCountTruncatesToAllSamplesAndRetainsZeroMatrix() throws Exception {
        var request = prepare(0, 0, 0, 0, 0, 0);
        request.remove("pca_components");
        run(0, request);
        assertArrayEquals(new double[]{0,0,0}, eigenvalues(), 0.0);
        for (String row : Files.readAllLines(temp.resolve("fit").resolve(VECTORS)))
            assertEquals(5, row.split("\\s+").length);
        assertTrue(Files.readString(temp.resolve("fit/WARNINGS.md")).contains("reduced to the sample count"));
        verify(0);
    }

    @Test void reportsCutThroughRepeatedEigenvalueWithoutRotatingIt() throws Exception {
        var request = prepare(3,0,1,0,0,1);
        run(0, request);
        assertTrue(Files.readString(temp.resolve("fit/WARNINGS.md")).contains("splits tied"));
        verify(0);
    }

    @Test void singleSubjectAndSmallSignedValuesKeepScale() throws Exception {
        var request = prepare(-1e-25f);
        Files.writeString(temp.resolve("matrix.grm.id"), "A\t001\n");
        run(0, request);
        assertArrayEquals(new double[]{-1e-25f}, eigenvalues(), 0.0);
        assertTrue(Files.readString(temp.resolve("fit/WARNINGS.md")).contains("negative eigenvalues"));
        verify(0);
    }

    private Map<String,Object> prepare(float... triangle) throws Exception {
        var bytes = ByteBuffer.allocate(4 * triangle.length).order(ByteOrder.LITTLE_ENDIAN);
        for (float value : triangle) bytes.putFloat(value);
        Files.write(temp.resolve("matrix.grm.bin"), bytes.array());
        Files.writeString(temp.resolve("matrix.grm.id"), IDS);
        var request = new LinkedHashMap<String,Object>();
        request.put("schema_version", 1);
        request.put("mode", "RUN");
        request.put("model", "PCA");
        request.put("profile", "GCTA-1.94.1");
        request.put("engine", "native");
        request.put("out", "fit");
        request.put("preparation_note", "Synthetic lower triangle in composite sample order");
        request.put("grms", List.of(Map.of("values", "matrix.grm.bin", "ids", "matrix.grm.id")));
        request.put("pca_components", 2);
        return request;
    }

    private double[] eigenvalues() throws Exception {
        return Files.readAllLines(temp.resolve("fit").resolve(VALUES)).stream().mapToDouble(Double::parseDouble).toArray();
    }

    private double[][] eigenvectors() throws Exception {
        var lines = Files.readAllLines(temp.resolve("fit").resolve(VECTORS));
        assertEquals(3, lines.size());
        var ids = IDS.lines().toList();
        double[][] matrix = new double[3][2];
        for (int i = 0; i < lines.size(); i++) {
            String[] row = lines.get(i).strip().split("\\s+");
            assertEquals(4, row.length);
            assertEquals(ids.get(i), row[0] + "\t" + row[1]);
            matrix[i] = Arrays.stream(row, 2, 4).mapToDouble(Double::parseDouble).toArray();
        }
        return matrix;
    }

    private String run(int expected, Map<String,Object> request) throws Exception {
        Path file = temp.resolve("request.json");
        Files.write(file, RsemJson.bytes(request));
        return invoke(expected, "--request", file);
    }

    private void verify(int expected) {
        invoke(expected, "--verify", temp.resolve("fit"));
    }

    private static String invoke(int expected, String mode, Path path) {
        var log = new ByteArrayOutputStream();
        try (var output = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int code = GctaWorkflowCli.run(new String[]{mode, path.toString()}, output, output);
            String text = log.toString(StandardCharsets.UTF_8);
            assertEquals(expected, code, text);
            return text;
        }
    }
}
