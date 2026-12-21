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
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

import static org.junit.jupiter.api.Assertions.*;

final class ShaPrsLdTest {
    @TempDir Path tmp;
    private final Map<String,Object> manifest = new HashMap<>();
    private final List<String> warnings = new ArrayList<>();

    // Deliberately permute rows and columns. Include extra columns as produced by the summary stage.
    private static final String HEADER = "SNP\tQval\tSE_B\tlFDR\tSE_A\tA1.y\tA2.y\tA1.x\tA2.x\trho\n";
    private static final String A = "a\t4\t1\t0.5\t2\tA\tC\tA\tC\t0\n";
    private static final String B = "b\t0\t2\t1\t1\tG\tA\tA\tG\t0\n";
    private static final String WEIGHTS = HEADER + B + A;
    private static final String LEFT = "SNP a b\na 1 .2\nb .2 1\n";
    private static final String RIGHT = "SNP\t a\tb\na\t1\t0.6\nb\t0.6\t1\n";

    private Map<String,String> inputs(String weights, String left, String right) throws IOException {
        return Map.of("weights", Files.writeString(tmp.resolve("weights.tsv"), weights).toString(),
                "ld-a", Files.writeString(tmp.resolve("A.tsv"), left).toString(),
                "ld-b", Files.writeString(tmp.resolve("B.tsv"), right).toString());
    }

    private double[][] result(String weights, String left, String right) throws Exception {
        ShaPrsLd.run(inputs(weights, left, right), tmp, manifest, warnings);
        var lines = Files.readAllLines(tmp.resolve("ld.tsv"));
        String[] ids = left.lines().findFirst().orElseThrow().split("\\s+");
        assertEquals(String.join("\t", ids), lines.get(0));
        assertEquals(ids.length, lines.size());
        double[][] r = new double[ids.length - 1][ids.length - 1];
        for (int i = 0; i < r.length; i++) {
            String[] row = lines.get(i + 1).split("\t");
            assertEquals(ids.length, row.length);
            assertEquals(ids[i + 1], row[0]);
            for (int j = 0; j < r.length; j++) r[i][j] = Double.parseDouble(row[j + 1]);
            assertEquals(1, r[i][i], 1e-14);
            for (int j = 0; j < i; j++) assertEquals(r[j][i], r[i][j], 0);
        }
        return r;
    }

    @Test void unequalPrecisionsAndOneSwapAcrossPermutedWeightRows() throws Exception {
        String extra = "other\t0\t1\t1\t1\tC\tG\tC\tG\t0\n";
        double[][] r = result(WEIGHTS + extra, LEFT, RIGHT);
        // Standardized proximal and signed adjunct coefficients are (3,1)/sqrt(10), (2,-1)/sqrt(5).
        assertEquals((6 * .2 - .6) / Math.sqrt(50), r[0][1], 1e-14);
        assertEquals(2, manifest.get("variants"));
        assertEquals(1, manifest.get("flipped_variants"));
        assertEquals(1, manifest.get("ignored_weight_rows"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("outside the selected LD block")));
        for (String k : List.of("weights_sha256","ld_a_sha256","ld_b_sha256"))
            assertTrue(manifest.get(k).toString().matches("[a-fA-F0-9]{64}"));
    }

    @Test void twoSwapsPreserveSignedAdjunctCorrelation() throws Exception {
        String x = LEFT.replace(".2", "-.2"), y = RIGHT.replace("0.6", "-.6");
        String same = HEADER + B.replace("b\t0\t2", "a\t0\t1") + B.replace("b\t0\t2", "b\t0\t1");
        double[][] r = result(same, x, y);
        assertEquals(-.4, r[0][1], 1e-14);
        assertEquals(2, manifest.get("flipped_variants"));
    }

    @Test void proximalOnlyAndSharedMarkersNormalizeIndependently() throws Exception {
        String weights = HEADER + A.replace("0.5", "0") + B;
        double[][] r = result(weights, LEFT, RIGHT);
        assertEquals(.2 * 2 / Math.sqrt(5), r[0][1], 1e-14);
    }

    @Test void fiveMarkerProximalLimitPreservesNegativeAndZeroEntries() throws Exception {
        String left = "SNP e a c b d\ne 1 .3 0 0 0\na .3 1 0 0 0\nc 0 0 1 -.5 0\nb 0 0 -.5 1 0\nd 0 0 0 0 1\n";
        String right = left.replace(".3", "0").replace("-.5", "0");
        var weights = new StringBuilder(HEADER);
        for (String id : List.of("a","b","c","d","e")) weights.append(A.replace("a", id).replace("0.5","0"));
        double[][] r = result(weights.toString(), left, right);
        assertEquals(.3, r[0][1], 1e-14);
        assertEquals(-.5, r[2][3], 1e-14);
        assertEquals(0, r[4][0], 1e-14);
    }

    private void reject(String weights, String left, String right, String message) throws Exception {
        var options = inputs(weights, left, right);
        var ex = assertThrows(IOException.class, () -> ShaPrsLd.run(options, tmp, manifest, warnings));
        assertTrue(ex.getMessage().contains(message), ex.getMessage());
        assertFalse(Files.exists(tmp.resolve("ld.tsv")));
    }

    @Test void duplicateAndMissingWeights() throws Exception {
        reject(WEIGHTS + A, LEFT, RIGHT, "Duplicate weight");
        reject(HEADER + B, LEFT, RIGHT, "Missing weight");
        reject(WEIGHTS.replace("lFDR", "qvalue"), LEFT, RIGHT, "lFDR");
    }

    @ParameterizedTest
    @CsvSource({"rho,0.01,rho=0", "SE_A,0,positive", "SE_B,-1,positive", "SE_B,1e-200,precision",
            "lFDR,-0.01,lFDR", "lFDR,1.1,lFDR", "lFDR,NaN,finite", "rho,Infinity,finite",
            "A1.y,T,Align", "A2.y,A,Align", "A1.x,AA,single", "A2.x,N,single", "A2.x,A,Align"})
    void invalidWeights(String column, String replacement, String message) throws Exception {
        String[] row = A.strip().split("\t");
        row[List.of(HEADER.strip().split("\t")).indexOf(column)] = replacement;
        reject(HEADER + String.join("\t", row) + "\n" + B, LEFT, RIGHT, message);
    }

    @Test void rejectMismatchedAxesAndMalformedDimensions() throws Exception {
        reject(WEIGHTS, LEFT, RIGHT.replace("a\tb", "b\ta"), "column order");
        reject(WEIGHTS, LEFT.replace("SNP a b","SNP a a"), RIGHT, "duplicate SNP");
        reject(WEIGHTS, LEFT.replace("SNP","ID"), RIGHT, "header");
        reject(WEIGHTS, LEFT, RIGHT.replace("b\t0.6","a\t0.6"), "Expected row b");
        reject(WEIGHTS, LEFT.replace("b .2 1\n",""), RIGHT, "Expected row b");
        reject(WEIGHTS, LEFT, RIGHT + "c .2 1\n", "Extra rows");
        reject(WEIGHTS, LEFT.replace("a 1 .2","a 1 .2 0"), RIGHT, "Expected row a");
    }

    @Test void rejectInvalidCorrelationsEvenWhenWeightsWouldMaskThem() throws Exception {
        String weights = HEADER + A.replace("0.5", "0") + B;
        reject(weights, LEFT, RIGHT.replace("0.6", "1.01"), "correlations in");
        reject(weights, LEFT, RIGHT.replace("0.6", "Infinity"), "finite");
        reject(weights, LEFT, RIGHT.replace("0.6\t1", "0.1\t1"), "Asymmetric");
        reject(weights, LEFT.replace("a 1 .2", "a .9 .2"), RIGHT, "diagonal");
    }

    @Test void unavailableInputsAreSkips() throws Exception {
        var options = new HashMap<>(inputs(WEIGHTS, LEFT, RIGHT));
        options.put("ld-b", tmp.resolve("absent.tsv").toString());
        assertThrows(VariantScoreAnalysis.Unavailable.class,
                () -> ShaPrsLd.run(options, tmp, manifest, warnings));
        assertFalse(Files.exists(tmp.resolve("ld.tsv")));
    }
}
