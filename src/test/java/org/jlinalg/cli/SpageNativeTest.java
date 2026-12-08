/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class SpageNativeTest {
    @TempDir Path dir;
    private int run(String operation, String dest, String... args) {
        var options = new ArrayList<>(List.of(operation, "--out", dir.resolve(dest).toString()));
        options.addAll(List.of(args));
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return SpageCli.run(options.toArray(String[]::new), stream, stream);
        }
    }
    private String file(String name, String contents) throws IOException {
        return Files.writeString(dir.resolve(name), contents).toString();
    }

    @Test void cosineFilterAndDistanceWeightsPreserveOriginalEdgeCases() {
        double[][] source = {{.8,.6},{.4,Math.sqrt(.84)},{0,1},{-1,0}};
        double[][] outcome = {{-5},{3},{50},{100}};
        var transfer = SpageModel.transfer(source, new double[]{1,0}, outcome, new int[]{0});
        assertEquals(2, transfer.eligible());
        assertEquals(-3, transfer.predictions()[0], 1e-12);
        var empty = SpageModel.transfer(source, new double[]{0,0}, outcome, new int[]{0});
        assertEquals(0, empty.eligible());
        assertEquals(0, empty.predictions()[0]);
        var one = SpageModel.transfer(new double[][]{{.5}}, new double[]{1}, outcome, new int[]{0});
        assertTrue(one.undefinedWeights());
        assertTrue(Double.isNaN(one.predictions()[0]));
        var identical = SpageModel.transfer(new double[][]{{1},{1}}, new double[]{1}, outcome, new int[]{0});
        assertTrue(identical.undefinedWeights());
        assertTrue(Double.isNaN(identical.predictions()[0]));
    }

    @Test void fiftiethNeighborTieUsesInputOrderAndIsDisclosed() {
        var x = new double[51][1]; var y = new double[51][1];
        for (int i = 0; i < 51; i++) {x[i][0]=.8; y[i][0]=i;}
        var result = SpageModel.transfer(x, new double[]{1}, y, new int[]{0});
        assertEquals(50, result.eligible());
        assertTrue(result.tiedBoundary());
        assertEquals(24.5, result.predictions()[0], 1e-12);
    }

    @Test void bothDomainsUseRetainedSourceVectors() throws Exception {
        double a = Math.sqrt(.75);
        double[][] rna = {{3,0},{-3,0},{0,1},{0,-1}};
        double[][] query = {{1,2*a},{-1,-2*a},{-a,.5},{a,-.5}};
        var fit = SpageModel.fit(rna, query, 1);
        assertEquals(.5, fit.cosines()[0], 1e-12);
        assertEquals(1, fit.retained());
        assertEquals(-1, fit.spatial()[2][0] * fit.reference()[0][0], 1e-12);
        assertThrows(IOException.class, () -> SpageModel.fit(rna, new double[][]{{0,2},{0,-2},{1,0},{-1,0}}, 1));
    }

    @Test void historicalRandomizedPcaMatchesNumpyAndSklearnInBothOrientations() {
        SpageRandomState rng = new SpageRandomState(0);
        assertEquals(1.764052345967664, rng.normal(), 1e-14);
        assertEquals(.4001572083672233, rng.normal(), 1e-14);
        assertFalse(SpageRandomizedPca.selected(500, 33, 15));
        assertTrue(SpageRandomizedPca.selected(501, 33, 15));
        assertFalse(SpageRandomizedPca.selected(501, 33, 30));
        assertRandomized(51,37,8,12.327993840595372,.25267238300591927,.01822533868534874,.024351478558319158);
        assertRandomized(37,51,3,12.415137409961309,.025433936696305264,-.012891542676185481,-.07236677505170913);
    }

    private static void assertRandomized(int n, int p, int k, double first, double p00, double p10, double p23) {
        var rng = new SpageRandomState(5);
        double[][] x = new double[n][p];
        for (double[] row : x) for (int j=0; j<p; j++) row[j]=rng.normal();
        var fit = SpageRandomizedPca.fit(new org.apache.commons.math3.linear.Array2DRowRealMatrix(x,false), k, new SpageRandomState(42));
        var projector = fit.loadings().multiply(fit.loadings().transpose());
        assertEquals(first, fit.singularValues()[0], 1e-11);
        assertEquals(p00, projector.getEntry(0,0), 1e-11);
        assertEquals(p10, projector.getEntry(1,0), 1e-11);
        assertEquals(p23, projector.getEntry(2,3), 1e-11);
    }

    private String matrix(String name, int n, boolean reference, boolean changeTarget) throws IOException {
        var s = new StringBuilder("cell_id\tZ\tA\tB\tG" + (reference ? "\tMissing" : "") + "\n");
        for (int i=0; i<n; i++) {
            s.append("c").append(i).append('\t').append(Math.cos(i*.13)).append('\t')
             .append(Math.sin(i*.57)).append('\t').append(Math.cos(i*.941)).append('\t')
             .append(changeTarget ? i*i : i%11);
            if (reference) s.append('\t').append(-3);
            s.append('\n');
        }
        return file(name, s.toString());
    }

    @Test void defaultTargetsAndHeldOutRefitThroughPublicCli() throws Exception {
        String ref = matrix("ref", 61, true, false), spatial = matrix("query", 19, false, false);
        assertEquals(0, run("predict", "raw", "--reference",ref,"--spatial",spatial,"--n-pv","3"));
        var lines = Files.readAllLines(dir.resolve("raw/predictions.tsv"));
        assertEquals("cell_id\tMissing", lines.get(0));
        assertEquals(-3, Double.parseDouble(lines.get(1).split("\t")[1]), 1e-12);
        String genes = file("list","G\n");
        for (int i=0;i<2;i++) {
            String data = i == 0 ? spatial : matrix("modified",19,false,true);
            assertEquals(0, run("leave-one-out","loo"+i,"--reference",ref,"--spatial",data,"--genes",genes,"--n-pv","2"));
        }
        assertEquals(Files.readString(dir.resolve("loo0/predictions.tsv")), Files.readString(dir.resolve("loo1/predictions.tsv")));
    }

    @Test void failShortReferenceOrConstantSharedColumnsWithoutPartialOutput() throws Exception {
        String shortRef = matrix("short",49,true,false), spatial = matrix("spatial",10,false,false);
        assertEquals(2, run("predict","fail","--reference",shortRef,"--spatial",spatial,"--n-pv","2"));
        assertFalse(Files.exists(dir.resolve("fail/predictions.tsv")));
        var constant = new SpageMatrix(List.of("1","2","3"),List.of("A"),new double[][]{{.1},{.1},{.1}});
        assertThrows(IOException.class, () -> constant.standardized(new int[]{0}));
    }

    @Test void clockAssemblyAlignsCellsAndFloorsMeasuredAndPredictedValues() throws Exception {
        var measured = file("observed","cell_id\tA\tExtra\nx\t-3\t6\ny\t1\t4\n");
        var imputed = file("imputed","cell_id\tB\tA\ny\t-1\t9\nx\t2\t9\n");
        var genes = file("order","B\nA\n");
        assertEquals(0, run("assemble-clock-input","clock","--measured",measured,"--predictions",imputed,"--genes",genes));
        assertEquals(List.of("cell_id\tB\tA","x\t2.0\t0.0","y\t0.0\t1.0"), Files.readAllLines(dir.resolve("clock/clock-input.tsv")));
    }
}
