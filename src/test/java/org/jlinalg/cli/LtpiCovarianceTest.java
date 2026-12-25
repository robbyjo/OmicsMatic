/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class LtpiCovarianceTest {
    @TempDir Path dir;
    private static final String H = "trait\th2\tscale\nB\t0.25\tobserved\nT\t0.36\tliability\nA\t0.64\tobserved\n";
    private static final String HEADER = "trait1\ttrait2\trg\tgcov_intercept\n";
    private static final String PAIRS = "A\tT\t-0.4\t0.25\nT\tB\t0.3\t-0.15\nB\tA\t-0.1\t0.2\n";
    private static final String S = "id\tB\tT\tA\nB\t0.25\t0.09\t-0.04\n"
            + "T\t0.09\t0.36\t-0.192\nA\t-0.04\t-0.192\t0.64\n";
    private static final String I = "id\tA\tB\tT\nA\t1.09\t0.2\t0.25\n"
            + "B\t0.2\t0.97\t-0.15\nT\t0.25\t-0.15\t1.03\n";
    private int sequence;

    private Path file(String name, String data) throws IOException {
        return Files.writeString(dir.resolve(name), data);
    }

    private Path run(int code, String... options) throws IOException {
        Path dest = dir.resolve("out-" + sequence++);
        var args = new ArrayList<>(List.of("covariance","--pi","T","--out",dest.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log, true, UTF_8)) {
            int actual = LtpiCli.run(args.toArray(String[]::new), console, console);
            assertEquals(code, actual, log.toString(UTF_8));
        }
        if (code != 0) {
            String status = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(status), log.toString(UTF_8));
            for (String name : List.of("gencov.tsv","envcov.tsv","total.tsv"))
                assertFalse(Files.exists(dest.resolve(name)), "Published partial output " + name);
        }
        return dest;
    }

    private Path pairs(int code, String h, String data) throws IOException {
        return run(code, "--h2", file("h.tsv",h).toString(), "--pairs", file("data.tsv",data).toString());
    }

    private static void matrix(Path path, String header, double[][] expected) throws IOException {
        var lines = Files.readAllLines(path);
        assertEquals(header, lines.get(0));
        assertEquals(expected.length + 1, lines.size());
        for (int i=0; i<expected.length; i++) {
            String[] values = lines.get(i+1).split("\t",-1);
            assertEquals(expected.length, values.length, "No row label in LTPI input");
            for (int j=0; j<values.length; j++)
                assertEquals(expected[i][j], Double.parseDouble(values[j]), 1e-13,
                        path.getFileName()+" row "+i+" column "+j);
        }
    }

    private static void checkThreeTraits(Path dest) throws IOException {
        String header = "T\tB\tA";
        double[][] g = {{.36,.09,-.192},{.09,.25,-.04},{-.192,-.04,.64}};
        double tb = -.15 * Math.sqrt(.64 * .75), ba = .2 * Math.sqrt(.75 * .36);
        double[][] e = {{.64,tb,.12},{tb,.75,ba},{.12,ba,.36}};
        matrix(dest.resolve("gencov.tsv"),header,g);
        matrix(dest.resolve("envcov.tsv"),header,e);
        matrix(dest.resolve("total.tsv"),header,new double[][]{
                {1,.09+tb,-.072},{.09+tb,1,-.04+ba},{-.072,-.04+ba,1}});
    }

    @Test void signedPairsUseNamedHeritabilitiesAndMoveOnlyTheTargetFirst() throws IOException {
        checkThreeTraits(pairs(0,H,HEADER+PAIRS));
    }

    @Test void upstreamNamesUseGcovIntAndIgnoreSecondTraitStatistics() throws IOException {
        String table = "p1\tp2\trg\th2_obs\th2_int\tgcov_int\n"
                + "A\tT\t-0.4\t0.22\t1.05\t0.25\n"
                + "T\tB\t0.3\t0.29\t1.01\t-0.15\n"
                + "B\tA\t-0.1\t0.31\t0.99\t0.2\n";
        checkThreeTraits(pairs(0,H,table));
    }

    @Test void jointCovariancesAreNotRescaledAndInterceptAxesAreAlignedByName() throws IOException {
        checkThreeTraits(run(0,"--s",file("S.tsv",S).toString(),"--i",file("I.tsv",I).toString()));
    }

    @Test void incompatibleOrAsymmetricJointAxesFail() throws IOException {
        Path s = file("S.tsv",S);
        for (String bad : List.of(I.replace("A","C"), I.replace("B\t0.2","B\t0.1")))
            run(2,"--s",s.toString(),"--i",file("I.tsv",bad).toString());
    }

    // The three native reports have different row orders. Only the diagnostic
    // gcov_intercept holds the fitted value. The plan records a constraint.
    private Path batch(int code, String setting, String diagnostic, String admitted) throws IOException {
        Path batch = Files.createTempDirectory(dir,"batch");
        Files.writeString(batch.resolve("pairs.tsv"),
                "trait1\ttrait2\tstatus\tpair\tgcov_intercept\n"
                + "A\tT\tOK\t1\t"+setting+"\nT\tB\tOK\t2\tfree\nB\tA\tOK\t3\tfree\n");
        Files.writeString(batch.resolve("correlations.tsv"),
                "trait1\ttrait2\tpair\trg\nT\tB\t2\t0.3\nB\tA\t3\t-0.1\n"+admitted);
        Files.writeString(batch.resolve("diagnostics.tsv"),
                "trait1\ttrait2\tpair\tstatus\traw_rg\tgcov_intercept\n"
                + "B\tA\t3\tOK\t-0.1\t0.2\n"+diagnostic+"T\tB\t2\tOK\t0.3\t-0.15\n");
        return run(code,"--h2",file("h.tsv",H).toString(),"--rg-dir",batch.toString());
    }

    private static final String FIT = "A\tT\t1\tOK\t-0.4\t0.25\n";
    private static final String ADMITTED = "A\tT\t1\t-0.4\n";

    @Test void nativeReportsJoinAdmittedPairsWithoutAssumingRowOrder() throws IOException {
        checkThreeTraits(batch(0,"free",FIT,ADMITTED));
    }

    @Test void aFixedInterceptIsNotAnEstimatedEnvironmentalCorrelation() throws IOException {
        batch(2,"0.25",FIT,ADMITTED);
    }

    @Test void diagnosesCannotSupplyAnUnadmittedOrFailedPair() throws IOException {
        batch(2,"free",FIT,"");
        batch(2,"free",FIT.replace("OK","FAIL2"),ADMITTED);
    }

    @Test void inconsistentPairNumbersOrRawCorrelationsFail() throws IOException {
        batch(2,"free",FIT.replace("\t1\t","\t4\t"),ADMITTED);
        batch(2,"free",FIT.replace("-0.4","-0.45"),ADMITTED);
    }

    @Test void missingAndReversedDuplicatePairsDoNotFillTheTriangle() throws IOException {
        pairs(2,H,HEADER+PAIRS.substring(0,PAIRS.lastIndexOf("B\tA")));
        pairs(2,H,HEADER+PAIRS.replace("B\tA\t-0.1\t0.2","T\tA\t-0.4\t0.25"));
        pairs(2,H,HEADER+PAIRS+"T\tA\t-0.4\t0.25\n");
    }

    @Test void traitNamesMustBeUniqueKnownAndIncludeTheTarget() throws IOException {
        pairs(2,H+"B\t0.3\tobserved\n",HEADER+PAIRS);
        pairs(2,H,HEADER+PAIRS.replace("A\tT","X\tT"));
        pairs(2,H.replace("T\t","U\t"),HEADER+PAIRS.replace("T","U"));
    }

    @Test void invalidHeritabilitiesAndCorrelationsAreNeverClippedOrFilled() throws IOException {
        for (String bad : List.of("-0.01","1.01","NaN","NA"))
            pairs(2,H.replace("0.36",bad),HEADER+PAIRS);
        for (String bad : List.of("-1.1","1.1","NaN","Infinity")) {
            pairs(2,H,HEADER+PAIRS.replace("-0.4",bad));
            pairs(2,H,HEADER+PAIRS.replace("-0.15",bad));
        }
    }

    @Test void absentInputSkipsWithoutPublishingAnyMatrix() throws IOException {
        Path out = run(3,"--h2",file("h.tsv",H).toString(),"--pairs",dir.resolve("absent.tsv").toString());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
    }

    @Test void indefiniteMatrixIsFlaggedWithoutReplacingItsSignedEntries() throws IOException {
        Path out = pairs(0,H,HEADER+"A\tT\t0.9\t0\nT\tB\t0.9\t0\nB\tA\t-0.9\t0\n");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT).contains("indefinite"));
        matrix(out.resolve("gencov.tsv"),"T\tB\tA",new double[][]{
                {.36,.27,.432},{.27,.25,-.36},{.432,-.36,.64}});
    }
}
