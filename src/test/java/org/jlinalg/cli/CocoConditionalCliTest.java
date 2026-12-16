/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class CocoConditionalCliTest {
    @TempDir Path dir;
    private static final String HEADER = "Region\tID\tGVAR\tN\tbeta\tSE\tp\n";
    private static final String PAIR = "r\tB\t1\t100\t0.1\t0.1\t0.2\nr\tA\t1\t100\t0.4\t0.1\t0.01\n";

    private Path run(int status, String stats, String matrix) throws Exception {
        Path input = Files.writeString(dir.resolve("stats.tsv"),HEADER+stats);
        Path out = dir.resolve("result");
        var args = new ArrayList<>(List.of("stepwise","--input",input.toString(),"--out",out.toString()));
        if (matrix!=null) {
            Path index = Files.writeString(dir.resolve("index.tsv"),"Region\tfile\nr\tmatrix.tsv\n");
            Files.writeString(dir.resolve("matrix.tsv"),matrix);
            args.addAll(List.of("--matrices",index.toString()));
        }
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(status,CocoConditionalCli.run(args.toArray(String[]::new),log,log),bytes::toString);
        }
        assertTrue(Files.exists(out.resolve("analysis-status.json")));
        if (status!=0) {
            assertTrue(bytes.toString().contains(status==3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(out.resolve("results.tsv")));
            assertFalse(Files.exists(out.resolve("regions.tsv")));
        }
        return out;
    }

    @Test void matrixOrderAndStrictCutoff() throws Exception {
        Path out = run(0,PAIR,"ID\tB\tA\nA\t0.9\t1\nB\t1\t0.9\n");
        var rows = Files.readAllLines(out.resolve("results.tsv"));
        assertEquals(3,rows.size());
        assertTrue(rows.get(1).startsWith("r\t1\tA\t"));
        String[] b = rows.get(2).split("\t");
        double y = 1+.085*100/99;
        double aN = (y-.16)/.01+1, bN = (y-.01)/.01+1;
        assertEquals(.1-.9*aN*.4/bN,Double.parseDouble(b[12]),1e-12);
        assertEquals(Math.sqrt(y/bN),Double.parseDouble(b[13]),1e-12);
    }

    @Test void singletonPreservesPAndPooledCorrection() throws Exception {
        Path out = run(0,"a\tx\t4\t20\t0.1\t0.05\t0.005\nb\ty\t2\t30\t0.5\t0.1\t0.7\n",null);
        String[] first = Files.readAllLines(out.resolve("results.tsv")).get(1).split("\t");
        assertEquals(.005,Double.parseDouble(first[15]));
        assertEquals(Math.exp(.2),Double.parseDouble(first[17]),1e-12);
        assertEquals(.01,Double.parseDouble(first[18]),1e-12);
        assertEquals("true",first[19]);
    }

    @Test void deduplicatesBeforeSorting() throws Exception {
        String stats = PAIR.replace("0.4","0.1");
        Path out = run(0,stats,"ID\tA\tB\nB\t0\t1\nA\t1\t0\n");
        assertTrue(Files.readString(out.resolve("omitted.tsv")).contains("A\tduplicate_beta"));
        assertTrue(Files.readString(out.resolve("results.tsv")).contains("r\t1\tB\t"));
    }

    @Test void noCandidatesIsAnError() throws Exception {
        run(2,PAIR,"ID\tA\tB\nA\t1\t-.91\nB\t-.91\t1\n");
    }
    @Test void partialNAFails() throws Exception {
        run(2,PAIR,"ID\tA\tB\nA\t1\tNA\nB\tNA\t1\n");
    }
    @Test void tiedInitialScoresFail() throws Exception {
        run(2,PAIR.replace("0.4","-0.1"),"ID\tA\tB\nA\t1\t0\nB\t0\t1\n");
    }
    @Test void matrixMissing() throws Exception { run(3,PAIR,null); }
}
