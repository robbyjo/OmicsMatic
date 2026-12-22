/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ArtmsQuantificationTest {
    @TempDir Path dir;
    private Path keys, evidence, contrast;
    private int number;

    @BeforeEach void input() throws IOException {
        StringBuilder key = new StringBuilder("RawFile\tIsotopeLabelType\tCondition\tBioReplicate\tRun\n");
        StringBuilder data = new StringBuilder("Raw file\tProteins\tLeading razor protein\tModified sequence\tCharge\tIntensity\tModifications\n");
        for (int i=0;i<4;i++) {
            key.append("r"+i+"\tL\t"+(i<2 ? "A" : "B")+"\tS"+i+"\tR"+i+"\n");
            int[] values = {256<<i,128,16<<(i%2)};
            for (int j=0;j<3;j++) data.append("r"+i+"\tP"+j+"\tP"+j+"\t_X"+j+"_\t2\t"+values[j]+"\tUnmodified\n");
        }
        keys = Files.writeString(dir.resolve("keys"),key);
        evidence = Files.writeString(dir.resolve("evidence"),data);
        contrast = Files.writeString(dir.resolve("contrast"),"A-B\n");
    }

    private Path output() { return dir.resolve("test"+number); }

    private String invoke(int code, String... options) throws IOException {
        var args = new ArrayList<>(List.of("quantify-native","--evidence",evidence.toString(),"--keys",keys.toString(),
                "--contrasts",contrast.toString(),"--out",output().toString()));
        args.addAll(List.of(options));
        var text = new ByteArrayOutputStream();
        try (var log = new PrintStream(text)) {
            assertEquals(code,ArtmsCli.run(args.toArray(String[]::new),log,log),text.toString());
        }
        if (code!=0) {
            assertFalse(Files.exists(output().resolve("results")));
            assertFalse(Files.exists(output().resolve("msstats-input.tsv")));
            assertTrue(Files.readString(output().resolve("WARNINGS.md")).contains(code==2 ? "FAIL2" : "SKIP3"));
        }
        return text.toString();
    }

    @Test void checksSignedEffectsAndCompanionTables() throws IOException {
        assertTrue(invoke(0).contains("Reference design"));
        Path results = output().resolve("results");
        var finite = Files.readAllLines(results.resolve("finite-tests.tsv"));
        assertEquals(3,finite.size());
        String[] p = finite.get(1).split("\t");
        assertEquals("P0",p[0]);
        assertEquals(-2,Double.parseDouble(p[2]),1e-10);
        assertEquals(Math.sqrt(.5),Double.parseDouble(p[3]),1e-10);
        assertEquals(2,Double.parseDouble(p[5]),1e-10);
        assertEquals(0.105572809,Double.parseDouble(p[6]),1e-8);
        assertEquals("P0\t8.5\t10.5",Files.readAllLines(results.resolve("group-quantification.tsv")).get(1));
        assertEquals("P0\t8.0\t9.0\t10.0\t11.0",Files.readAllLines(results.resolve("sample-quantification.tsv")).get(1));
        assertTrue(Files.readAllLines(results.resolve("model-qc.tsv")).get(1).endsWith("\t-0.5\t8.5"));
        assertEquals(229,Files.readAllLines(results.resolve("experiment-power.tsv")).size());
        assertEquals(172,Files.readAllLines(results.resolve("sample-size.tsv")).size());
        number++;
        Files.writeString(contrast,"B-A\n");
        invoke(0);
        assertTrue(Files.readString(output().resolve("results/finite-tests.tsv")).contains("P0\tB-A\t2.0\t"));
    }

    @Test void invalidContrastOrRepeatedDesignHasNoPartialResults() throws IOException {
        for (String invalid : List.of("A-A","A-absent","A+B","A-B\nB-A","A-B\t2","A-B\nA-B")) {
            Files.writeString(contrast,invalid);
            invoke(2);
            number++;
        }
        Files.writeString(contrast,"A-B");
        Files.writeString(keys,Files.readString(keys).replace("S3","S0"));
        assertTrue(invoke(2).contains("independent"));
    }

    @Test void unavailableInputAndInvalidProfileAreDistinct() throws IOException {
        assertTrue(invoke(2,"--modification","unknown").contains("AB or PH"));
        number++;
        evidence = dir.resolve("missing");
        assertTrue(invoke(3).contains("Restore"));
    }

    @Test void degenerateDesignVarianceKeepsValidTests() throws IOException {
        Files.writeString(evidence,Files.readString(evidence).replace("\t32\t","\t16\t"));
        assertTrue(invoke(0).contains("Skipped experiment-power.tsv"));
        Path results = output().resolve("results");
        assertEquals(2,Files.readAllLines(results.resolve("finite-tests.tsv")).size());
        assertFalse(Files.exists(results.resolve("sample-size.tsv")));
        assertFalse(Files.exists(results.resolve("experiment-power.tsv")));
    }

    @Test void noFiniteEffectsFailsClosed() throws IOException {
        Files.writeString(evidence,Files.readString(evidence).replaceAll("(?m)\\t(512|1024|2048)\\t","\t256\t")
                .replace("\t32\t","\t16\t"));
        assertTrue(invoke(2).contains("No finite"));
    }

    @Test void iterationLimitIsOnlyRetainedForSourceComparison() throws IOException {
        // Normalized UPS1 values with the same six censored cells as the original fit.
        double[][] values = {
            {22.767246361298522,23.511868162603236,23.109086746252203,22.103608628420172,26.406664074124155},
            {22.42250913185389,23.327379267414123,23.153137930934356,22.141916671017984,26.419089637590336},
            {22.794655567238024,23.862552119844,23.23557530638604,22.920656099882496,26.607464754242876},
            {0,0,22.194279984571427,0,26.056998175415167},
            {22.384447377746344,0,22.70569400374388,21.850275744977285,26.08102954168243},
            {21.38442633865459,0,0,21.780786157443575,26.215236271101862}};
        boolean[][] censored = new boolean[6][5];
        for (int j=0;j<5;j++) {
            double min = Double.POSITIVE_INFINITY;
            for (double[] row : values) if (row[j]>0) min = Math.min(min,row[j]);
            for (int i=0;i<6;i++) if (values[i][j]==0) {
                values[i][j] = .99*min;
                censored[i][j] = true;
            }
        }
        assertThrows(IOException.class,()->MsstatsAft.impute(values,censored));
        var fit = MsstatsAft.impute(values,censored,true);
        assertFalse(fit.converged());
        assertEquals(30,fit.iterations());
        assertEquals(21.4985839586162,values[3][0],1e-9);
    }
}
