/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class PoolrInputsTest {
    @TempDir Path tmp;
    private final Map<String,Object> manifest = new HashMap<>();
    private final List<String> warnings = new ArrayList<>();
    private static final String TRAITS = """
            sample\tx\ty\tz
            A\t1\t1\tNA
            B\t2\t2\t8
            C\t3\t1\t6
            D\t4\tNA\t4
            E\t5\t3\t2
            """;

    private PoolrInputs.Data read(String key, String text, String... policy) throws IOException {
        Path file = Files.writeString(tmp.resolve("data.tsv"), text);
        var options = new HashMap<>(Map.of(key, file.toString()));
        if (policy.length > 0) options.put("missing", policy[0]);
        return PoolrInputs.read(options, manifest, warnings);
    }

    @Test void requiresOneInputAndAValidMissingPolicy() {
        for (Map<String,String> options : List.of(Map.<String,String>of(),
                Map.of("traits","a","eigen","b"), Map.of("matrix","a","traits","b"),
                Map.of("eigen","a","missing","fail"), Map.of("matrix","a","missing","pairwise"),
                Map.of("traits","a","missing","omit"))) {
            var ex = assertThrows(IOException.class, () -> PoolrInputs.read(options, manifest, warnings));
            assertFalse(ex instanceof VariantScoreAnalysis.Unavailable);
        }
        assertThrows(VariantScoreAnalysis.Unavailable.class, () -> PoolrInputs.read(
                Map.of("traits", tmp.resolve("absent").toString()), manifest, warnings));
    }

    @Test void matrixPreservesLabelsAndIndefiniteEntries() throws IOException {
        var d = read("matrix", "id\tz\tx\ty\nz\t1\t0.9\t-0.9\nx\t0.9\t1\t0.9\ny\t-0.9\t0.9\t1\n");
        assertEquals(List.of("z","x","y"), d.names());
        assertArrayEquals(new double[]{1,.9,-.9}, d.matrix()[0]);
        assertArrayEquals(new double[]{-.9,.9,1}, d.matrix()[2]);
        assertNull(d.observations());
        assertNull(d.eigenvalues());
        assertEquals("matrix",manifest.get("input_kind"));
        assertEquals(FollowupSupport.hash(tmp.resolve("data.tsv")), manifest.get("input_sha256"));
        assertEquals(d.names(), manifest.get("traits_in_column_order"));
    }

    @Test void rejectsMatrixMisalignmentAndInvalidCoefficients() {
        for (String body : List.of("y\t1\t0\nx\t0\t1", "x\t1\t0\nx\t0\t1", "x\t1\t0",
                "x\t1\t0\ny\t0\t1\nz\t0\t1", "x\t1\t.1\ny\t.1000000001\t1",
                "x\t.99999\t0\ny\t0\t1", "x\t1\t-1.1\ny\t-1.1\t1", "x\t1\tNA\ny\tNA\t1",
                "x\t1\tNaN\ny\tNaN\t1", "x\t1\t\ny\t0\t1", "x\t1\t0\ny\t0\t1\t2")) {
            assertThrows(IOException.class, () -> read("matrix","id\tx\ty\n" + body + "\n"), body);
        }
        assertThrows(IOException.class, () -> read("matrix", "id\tx\tx\nx\t1\t0\nx\t0\t1\n"));
        assertThrows(IOException.class, () -> read("matrix", "id\tx\nx\t1\n"));
    }

    @Test void eigenvaluesPreserveOrderSignAndMultiplicity() throws IOException {
        var d = read("eigen","eigenvalue\n0.5\n-0.5\n3.5\n0.5\n");
        assertArrayEquals(new double[]{.5,-.5,3.5,.5}, d.eigenvalues());
        assertTrue(d.names().isEmpty());
        assertNull(d.matrix());
        assertNull(d.observations());
    }

    @Test void requiresOneFiniteEigenvalueColumnAndAtLeastTwoValues() {
        for (String data : List.of("eigenvalue\n", "eigenvalue\n1\n", "eigenvalue\n1\nInfinity\n",
                "eigenvalue\nNA\n0.1\n", "eigenvalue\n1\n2\t3\n", "eigenvalue\tid\n1\ta\n2\tb\n",
                "ev\n1\n2\n")) assertThrows(IOException.class, () -> read("eigen",data));
    }

    @Test void completeRowsUseOneCommonSampleSet() throws IOException {
        var d = read("traits", TRAITS, "complete");
        assertEquals(List.of("x","y","z"), d.names());
        assertEquals(Math.sqrt(3.0/7), d.matrix()[0][1], 1e-14);
        assertEquals(-1, d.matrix()[0][2], 1e-14);
        assertEquals(-Math.sqrt(3.0/7), d.matrix()[1][2], 1e-14);
        for (int[] counts : d.observations()) assertArrayEquals(new int[]{3,3,3},counts);
        assertEquals(5, manifest.get("sample_rows"));
        assertEquals(2, manifest.get("omitted_rows"));
        assertEquals(2L, manifest.get("missing_cells"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("omitted 2")));
    }

    @Test void pairwiseCentersEachOverlapIndependently() throws IOException {
        var d = read("traits", TRAITS, "pairwise");
        assertArrayEquals(new int[]{5,4,4},d.observations()[0]);
        assertArrayEquals(new int[]{4,4,3},d.observations()[1]);
        assertArrayEquals(new int[]{4,3,4},d.observations()[2]);
        assertEquals(15/Math.sqrt(385),d.matrix()[0][1],1e-14);
        assertEquals(-Math.sqrt(3.0/7),d.matrix()[2][1],1e-14);
        assertEquals(-1,d.matrix()[0][2],1e-14);
        assertEquals(d.matrix()[0][1],d.matrix()[1][0]);
        assertEquals(0,manifest.get("omitted_rows"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("indefinite")));
    }

    @Test void rejectsMissingOrDuplicateIdsAndMalformedTraitsEvenIfOmitted() {
        assertTrue(assertThrows(IOException.class, () -> read("traits", TRAITS)).getMessage().contains("--missing"));
        for (String body : List.of("A\t1\tNA\nA\t2\t3\nB\t3\t4", "NA\t1\tNA\nA\t2\t3\nB\t3\t4",
                "A\t1\tNA\nB\t2\t3", "A\t.\tNA\nB\t3\t4\nC\t7\t8", "A\tInfinity\tNA\nB\t3\t4\nC\t7\t8",
                "A\t2\t\nB\t3\t4\nC\t7\t8", "A\t1\nB\t2\t3\nC\t3\t4")) {
            assertThrows(IOException.class, () -> read("traits","id\tx\ty\n" + body + "\n","complete"), body);
        }
    }

    @Test void rejectsConstantOrInsufficientOverlap() {
        for (String body : List.of("A\t1\t1\nB\t1\t2\nC\t3\tNA", "A\t1\tNA\nB\t2\t2\nC\tNA\t1",
                "A\t1\t1\nB\t2\t1\nC\t3\t1")) {
            assertThrows(IOException.class, () -> read("traits","id\tx\ty\n" + body + "\n","pairwise"),body);
        }
    }

    @Test void handlesOppositeExtremeUnitsAndHighOffsets() throws IOException {
        var d = read("traits", "id\tx\ty\tz\nA\t-1e308\t1e-310\t10000000000000000\n"
                + "B\t0\t0\t10000000000000002\nC\t1e308\t-1e-310\t10000000000000004\n");
        assertEquals(-1,d.matrix()[0][1],1e-14);
        assertEquals(1,d.matrix()[0][2],1e-14);
        assertEquals(1,d.matrix()[2][2]);
        assertEquals("fail",manifest.get("missing_policy"));
    }
}
