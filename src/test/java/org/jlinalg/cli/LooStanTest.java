/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LooStanTest {
    @TempDir Path tmp;
    private static final String HEADER = "lp__,accept_stat__,stepsize__,treedepth__,n_leapfrog__,"
            + "divergent__,energy__,weights.1,weights.2,weights.3,weights.4,z,sigma2";
    private static final String ROW = "-101,0.95,0.02,5,31,0,300,0.1,0.2,0.3,0.4,0,0.5";

    @Test void parsesByNameKeepsPrecisionAndWarnsOnDiagnostics() throws Exception {
        Path csv = tmp.resolve("fit.csv");
        Files.writeString(csv, "# stan_version_major = 2\n\n"
                + HEADER.replace("weights.1,weights.2", "weights.2,weights.1") + ",other\n"
                + "# Adaptation terminated\n"
                + "-99,0.3,0.02,10,1023,1,300,0.2,0.12345678901234567,0.3,0.37654321098765433,0,0.5,8\n"
                + ROW + ",7\n# Elapsed Time\n");
        var draws = new ArrayList<LooStan.Draw>();
        var warnings = new ArrayList<String>();
        LooStan.readChain(csv,3,2,1,draws,warnings);
        assertEquals(2, draws.size());
        assertEquals(3, draws.get(0).chain());
        assertEquals(1, draws.get(0).draw());
        assertEquals(2, draws.get(1).draw());
        assertEquals(0.5, draws.get(1).sigma2());
        assertArrayEquals(new double[]{0.12345678901234567,0.2,0.3,0.37654321098765433},draws.get(0).pi());
        assertArrayEquals(new double[]{0.2,0.1,0.3,0.4},draws.get(1).pi());
        for (String key : List.of("divergences","maximum tree depth","E-BFMI"))
            assertTrue(warnings.stream().anyMatch(w -> w.contains(key) && w.contains("chain 3")),key);
    }

    @Test void inverseGammaPriorsAllowVariancesAboveOne() throws Exception {
        Path csv = tmp.resolve("fit.csv");
        Files.writeString(csv,HEADER + "\n" + ROW.replace("0.4,0,0.5","0.4,0.6931471805599453,2") + "\n");
        var draws = new ArrayList<LooStan.Draw>();
        var warnings = new ArrayList<String>();
        for (int prior : List.of(2,3)) LooStan.readChain(csv,1,1,prior,draws,warnings);
        assertEquals(2,draws.size());
        assertEquals(2.0,draws.get(1).sigma2());
        assertTrue(warnings.isEmpty());
        assertThrows(IOException.class,() -> LooStan.readChain(csv,1,1,1,draws,warnings));
        assertEquals(2,draws.size());
    }

    @Test void rejectsCorruptOrIncompleteChainWithoutAppendingPartialDraws() throws Exception {
        Path csv = tmp.resolve("fit.csv");
        var draws = new ArrayList<LooStan.Draw>();
        var warnings = new ArrayList<String>();
        String good = HEADER + "\n" + ROW + "\n";
        for (String bad : List.of(
                "", good, good + ROW + "\n" + ROW,
                good.replace("weights.4","weights.3") + ROW,
                good.replace("lp__","unknown__") + ROW,
                good + ROW + ",4", good + ROW.replace("300","NaN"),
                good + ROW.replace("0.95","1.5"), good + ROW.replace("5,31","11,31"),
                good + ROW.replace("31,0","31,2"), good + ROW.replace("0.1,0.2","0,0.3"),
                good + ROW.replace("0.3","0.3001"), good + ROW.replace("0.5","0.25"),
                good + ROW.replace("0.5","Infinity"), good + ROW.replace("0.5","0"))) {
            Files.writeString(csv,bad);
            assertThrows(IOException.class,() -> LooStan.readChain(csv,1,2,1,draws,warnings),bad);
            assertTrue(draws.isEmpty());
            assertTrue(warnings.isEmpty());
        }
    }

    @Test void writesPairedVariancesAndInitializesAtTheSamplingScale() throws Exception {
        Path file = tmp.resolve("data.json");
        double[][] beta = {{-0.1,0.2},{0.012,0.003}};
        double[][] se2 = {{1e-7,3e-7},{4e-7,2e-7}};
        double start = LooStan.writeData(file,beta,se2,1.5,1);
        assertEquals(1.2e-6,start,1e-18);
        String json = Files.readString(file).replaceAll("\\s","");
        assertEquals("{\"N\":2,\"alpha\":1.5,\"prior\":1,\"effect_pair\":[[-0.1,0.2],[0.012,0.003]],"
                + "\"se2\":[[1.0E-7,3.0E-7],[4.0E-7,2.0E-7]]}",json);
        double vague = LooStan.writeData(file,beta,se2,1.5,3);
        assertTrue(vague > start && vague < LooStan.writeData(file,beta,se2,1.5,2));
        for (double[] bad : new double[][]{{1},{0,1},{1,-1},{Double.NaN,1},{1,Double.MIN_VALUE}})
            assertThrows(IOException.class,() -> LooStan.writeData(file,beta,new double[][]{se2[0],bad},1.5,1));
    }

    @Test void missingRuntimeIsUnavailableAndBadInputsLeaveNoFitFiles() throws Exception {
        double[][] x = {{0.1,0.2}};
        assertThrows(VariantScoreAnalysis.Unavailable.class,() ->
                LooStan.sample(tmp.resolve("missing"),tmp,x,x,1.5,1,2,10,10,42,1,0.9,new ArrayList<>()));
        // An executable is present, but the invalid input must prevent process launch.
        Path java = Path.of(System.getProperty("java.home"),"bin",
                System.getProperty("os.name").startsWith("Windows") ? "java.exe" : "java");
        var error = assertThrows(IOException.class,() ->
                LooStan.sample(java,tmp,x,new double[][]{{0.1,0}},1.5,1,2,10,10,42,1,0.9,new ArrayList<>()));
        assertTrue(error.getMessage().contains("sampling variances"));
        try (var files = Files.list(tmp)) {
            assertEquals(0,files.count());
        }
    }

    private static List<LooStan.Draw> chains(double[]... values) {
        var draws = new ArrayList<LooStan.Draw>();
        for (int c = 0; c < values.length; c++)
            for (int j = 0; j < values[c].length; j++)
                draws.add(new LooStan.Draw(c+1,j+1,new double[]{0.1,0.2,0.3,0.4},values[c][j]));
        return draws;
    }

    @Test void splitRhatUsesTiedRanksOddChainsAndFoldedScale() throws Exception {
        // Reference values use midranks, Python statistics.NormalDist and sample variances.
        var odd = chains(new double[]{1,2,3,13,6,3,4},new double[]{1,2,1,9,6,5,8});
        double[] rhat = LooStan.splitRhat(odd);
        assertEquals(1.9176532899368497,rhat[4],1e-12);
        for (int i = 0; i < 4; i++) assertTrue(Double.isNaN(rhat[i]));
        var scale = chains(new double[]{9,11,8,12,9,11,8,12},new double[]{1,19,2,18,1,19,2,18});
        assertEquals(1.975023797027053,LooStan.splitRhat(scale)[4],1e-12);
        assertTrue(Double.isNaN(LooStan.splitRhat(chains(new double[]{2,1,3}))[4]));
        assertThrows(IOException.class,() -> LooStan.splitRhat(odd.subList(0,13)));
        assertThrows(IOException.class,() -> LooStan.splitRhat(odd.subList(1,14)));
    }

    @Test void surfacesSamplerMessagesWithoutExposingInputPaths() throws IOException {
        var log = tmp.resolve("diagnostic.log");
        var alerts = new ArrayList<String>();
        Files.writeString(log,"Elapsed Time 5 seconds\n");
        LooStan.checkMessages(log,2,3,alerts);
        assertTrue(alerts.isEmpty());
        Files.writeString(log," Exception: log_mix in /private/path\nException: scale\nWarning: control\n");
        LooStan.checkMessages(log,2,3,alerts);
        assertEquals(1,alerts.size());
        assertTrue(alerts.get(0).contains("prior 2 chain 3 reported 2 exception message(s) and 1 warning(s)"));
        assertFalse(alerts.get(0).contains("private"));
    }
}
