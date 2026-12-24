/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class LdscParallelCliTest {
    @TempDir Path dir;

    private static final String IDENTITY = "id\tA\tB\nA\t1\t0\nB\t0\t1\n";
    private static final String ZERO = "id\tA:A\tA:B\tB:B\nA:A\t0\t0\t0\nA:B\t0\t0\t0\nB:B\t0\t0\t0\n";
    private static final String CORRELATED = "id\tA\tB\nA\t1\t0.5\nB\t0.5\t1\n";

    private Path run(int expected, String covariance, String sampling, String... flags) throws IOException {
        Path folder = Files.createTempDirectory(dir,"matrices");
        Path s = folder.resolve("S.tsv"), v = folder.resolve("V.tsv"), dest = folder.resolve("results");
        if (covariance != null) Files.writeString(s,covariance);
        if (sampling != null) Files.writeString(v,sampling);
        var args = new ArrayList<>(List.of("parallel","--covariance",s.toString(),"--sampling",v.toString(),
                "--out",dest.toString()));
        args.addAll(List.of(flags));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(expected,GenomicsemToolsCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        if (expected != 0) {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(marker),log::toString);
            assertFalse(Files.exists(dest.resolve("parallel.tsv")));
            assertFalse(Files.exists(dest.resolve("retention.tsv")));
            if (Files.isDirectory(dest)) {
                assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
                assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
            }
        }
        return dest;
    }

    @Test void zeroNoiseTiesGiveNeitherACrossingNorAnExceedance() throws IOException {
        Path dest = run(0,IDENTITY,ZERO,"--profile","p150","--replicates","20","--diagonal","true",
                "--seed","1","--percentile","0.95");
        var lines = Files.readAllLines(dest.resolve("parallel.tsv"));
        assertEquals("mode\trank\tobserved\tthreshold\tdifference\tabove\tbelow",lines.get(0));
        assertEquals(5,lines.size());
        for (int i=0; i<4; i++) {
            var fields = lines.get(i+1).split("\t",-1);
            assertEquals(i<2 ? "FULL" : "DIAGONAL",fields[0]);
            assertEquals(i%2+1,Integer.parseInt(fields[1]));
            assertEquals(1,Double.parseDouble(fields[2]));
            assertEquals(1,Double.parseDouble(fields[3]));
            assertEquals(0,Double.parseDouble(fields[4]));
            assertEquals("false",fields[5]);
            assertEquals("false",fields[6]);
        }
        assertEquals(List.of("mode\tbefore_first_below\tlast_above","FULL\tInf\tNA","DIAGONAL\tInf\tNA"),
                Files.readAllLines(dest.resolve("retention.tsv")));
    }

    @Test void rankOnePassesAndRankTwoFallsBelowNull() throws Exception {
        Path dest = run(0,CORRELATED,ZERO,"--replicates","20","--diagonal","false");
        var lines = Files.readAllLines(dest.resolve("parallel.tsv"));
        assertEquals(3,lines.size());
        var xml=javax.xml.parsers.DocumentBuilderFactory.newInstance().newDocumentBuilder();
        assertEquals(3,xml.parse(dest.resolve("scree.svg").toFile()).getElementsByTagName("polyline").getLength());
        for (int i=1; i<=2; i++) {
            var fields = lines.get(i).split("\t");
            assertEquals(i == 1 ? 1.5 : 0.5,Double.parseDouble(fields[2]),1e-12);
            assertEquals(1,Double.parseDouble(fields[3]),1e-12);
            assertEquals(i == 1 ? 0.5 : -0.5,Double.parseDouble(fields[4]),1e-12);
            assertEquals(i == 1 ? "true" : "false",fields[5]);
            assertEquals(i == 1 ? "false" : "true",fields[6]);
        }
        assertEquals("FULL\t1\t1",Files.readAllLines(dest.resolve("retention.tsv")).get(1));
    }

    @Test void currentNullUsesObservedVariancesAndP150RequiresStandardization() throws IOException {
        String raw = "id\tA\tB\nA\t0.25\t0\nB\t0\t0.75\n";
        var dest = run(0,raw,ZERO,"--profile","current","--replicates","20");
        var rows = Files.readAllLines(dest.resolve("parallel.tsv"));
        assertEquals(.75,Double.parseDouble(rows.get(1).split("\t")[3]),1e-12);
        assertEquals(.25,Double.parseDouble(rows.get(2).split("\t")[3]),1e-12);
        run(2,raw,ZERO,"--profile","p150");
    }

    @Test void seededNoiseIsRepeatableAndDiagonalUsesAdditionalDraws() throws IOException {
        String variance = ZERO.replace("A:B\t0\t0\t0","A:B\t0\t0.04\t0");
        Path both = run(0,CORRELATED,variance,"--diagonal","true","--seed","42","--replicates","50");
        Path full = run(0,CORRELATED,variance,"--diagonal","false","--seed","42","--replicates","50");
        var lines = Files.readAllLines(both.resolve("parallel.tsv"));
        assertEquals(Files.readAllLines(full.resolve("parallel.tsv")),lines.subList(0,3));
        // Only the off-diagonal varies. Eigenvalues are 1 +/- absolute sampled covariance.
        assertTrue(Double.parseDouble(lines.get(1).split("\t")[3]) > 1);
        assertTrue(Double.parseDouble(lines.get(2).split("\t")[3]) < 1);
        assertNotEquals(lines.get(1).split("\t")[3],lines.get(3).split("\t")[3]);
    }

    @Test void missingMatricesSkipInsteadOfAssumingIndependentErrors() throws IOException {
        run(3,null,ZERO);
        run(3,IDENTITY,null);
    }

    @Test void validatesLabelsAndPackedDimension() throws IOException {
        run(2,IDENTITY.replace("id\tA\tB","id\tB\tA"),ZERO);
        run(2,IDENTITY.replace("B","A"),ZERO);
        run(2,IDENTITY,ZERO.replace("A:B","B:A"));
        run(2,IDENTITY,ZERO.replace("B:B\t0","A:A\t0"));
        run(2,IDENTITY,"id\tA:A\tB:B\nA:A\t0\t0\nB:B\t0\t0\n");
    }

    @Test void rejectsAsymmetryAndNonfiniteValues() throws IOException {
        run(2,IDENTITY.replace("A\t1\t0","A\t1\t0.1"),ZERO);
        run(2,IDENTITY,ZERO.replace("B:B\t0\t0\t0","B:B\t0\t0.1\t0"));
        run(2,IDENTITY.replace("A\t1","A\tNaN"),ZERO);
        run(2,IDENTITY,ZERO.replace("A:A\t0","A:A\tInfinity"));
    }

    @Test void diagonalComparisonCannotHideIndefiniteSamplingCovariance() throws IOException {
        String bad = "id\tA:A\tA:B\tB:B\nA:A\t1\t2\t0\nA:B\t2\t1\t0\nB:B\t0\t0\t1\n";
        run(2,IDENTITY,bad,"--diagonal","true");
    }

    @ParameterizedTest
    @ValueSource(strings={"--profile unknown","--seed 1.5","--replicates 0","--replicates -1",
            "--percentile 1.1","--percentile NaN","--diagonal sometimes"})
    void rejectsInvalidOptions(String option) throws IOException {
        run(2,IDENTITY,ZERO,option.split(" "));
    }

    @Test void observedAnalysisCannotImplyRetention() throws IOException {
        Path s=Files.writeString(dir.resolve("S.tsv"),CORRELATED);
        Path out=dir.resolve("observed");
        var args=new String[]{"parallel","--covariance",s.toString(),"--observed-only","true","--out",out.toString()};
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log)) {
            assertEquals(0,GenomicsemToolsCli.run(args,stream,stream),log::toString);
        }
        assertEquals(3,Files.readAllLines(out.resolve("observed.tsv")).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Observed values only"));
        assertFalse(Files.exists(out.resolve("retention.tsv")));
        assertFalse(Files.exists(out.resolve("draws.tsv")));
        run(2,CORRELATED,ZERO,"--observed-only","true");
    }

    @Test void missingFactorBackendCannotProducePartialCounts() throws IOException {
        run(3,CORRELATED,ZERO,"--fa","true");
        run(3,CORRELATED,ZERO,"--rscript",dir.resolve("absent").toString());
    }
}
