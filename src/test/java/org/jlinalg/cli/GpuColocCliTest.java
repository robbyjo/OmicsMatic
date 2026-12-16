/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class GpuColocCliTest {
    @TempDir Path tmp;
    static final String H = "signal\tvariant\tlbf\n";
    static final String L = H+"a\tv1\t0\na\tv2\t0\n";
    static final String R = H+"b\tv2\t0\nb\tv1\t0\n";

    Path check(String left, String right, int status, String... extra) throws Exception {
        Path dir = Files.createTempDirectory(tmp,"pair");
        Path x = dir.resolve("left"), y = dir.resolve("right"), out = dir.resolve("out");
        if (left != null) Files.writeString(x,left);
        Files.writeString(y,right);
        var args = new ArrayList<>(List.of("--left",x.toString(),"--right",y.toString(),"--out",out.toString()));
        args.addAll(Arrays.asList(extra));
        var b = new ByteArrayOutputStream();
        try (var log = new PrintStream(b)) {
            assertEquals(status,GpuColocCli.run(args.toArray(String[]::new),log,log),b::toString);
        }
        if (status != 0) {
            assertTrue(b.toString().contains(status == 3 ? "SKIP3" : "FAIL2"));
            assertTrue(Files.exists(out.resolve("WARNINGS.md")));
            assertFalse(Files.exists(out.resolve("pairs.tsv")));
            assertFalse(Files.exists(out.resolve("results.tsv")));
        }
        return out;
    }

    @Test void enumeratesBothOrdersAndUsesExplicitH4Rule() throws Exception {
        var out = check(L,R,0,"--h4","0");
        var row = Files.readAllLines(out.resolve("results.tsv")).get(1).split("\t");
        double[] mass = {1,2e-4,2e-4,2e-8,1e-5};
        for (int i=0; i<5; i++)
            assertEquals(mass[i]/Arrays.stream(mass).sum(),Double.parseDouble(row[i+7]),1e-15);
        var strict = check(L,R,0,"--h4",row[11]);
        var inclusive = check(L,R,0,"--h4",row[11],"--h4-rule","ge");
        assertEquals(1,Files.readAllLines(strict.resolve("results.tsv")).size());
        assertEquals(2,Files.readAllLines(inclusive.resolve("results.tsv")).size());
    }

    @Test void auditKeepsLowCoverageSelfAndDisjointPairs() throws Exception {
        Path dir = check(L,H+"b\tv2\t0\nb\tv3\t9\na\tv1\t1\nc\tv4\t1\n",0);
        String text = Files.readString(dir.resolve("pairs.tsv"));
        for (String status : List.of("low_overlap","same_signal","no_shared_variants"))
            assertTrue(text.contains(status));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("No pairs"));
        assertFalse(text.contains("NaN"));
    }

    @Test void blockColumnsContributeEvenWhenAbsentFromOneSignal() throws Exception {
        var dir = check(L,H+"b\tv1\t0\nc\tv2\t0\n",0,"--h4","0");
        var rows = Files.readAllLines(dir.resolve("results.tsv"));
        assertEquals(3,rows.size());
        var row = rows.get(1).split("\t");
        assertEquals(0.5,Double.parseDouble(row[5]));
        assertEquals(2,Double.parseDouble(row[8])/Double.parseDouble(row[9]),1e-13);
        assertEquals(0.002,Double.parseDouble(row[10])/Double.parseDouble(row[11]),1e-13);
    }

    @Test void dominantSharedAndDistinctLeadsAreStable() throws Exception {
        var dir = check(H+"x\tv1\t1000\nx\tv2\t-5\n",
                H+"y\tv1\t1000\ny\tv2\t-5\nz\tv1\t-5\nz\tv2\t1000\n",0);
        var rows = Files.readAllLines(dir.resolve("pairs.tsv"));
        assertEquals(1,Double.parseDouble(rows.get(1).split("\t")[11]),1e-13);
        assertEquals(1,Double.parseDouble(rows.get(2).split("\t")[10]),1e-13);
        assertFalse(rows.toString().contains("NaN"));
        assertEquals(2,Files.readAllLines(dir.resolve("results.tsv")).size());
    }

    @Test void marginalEffectsUseQuantitativeAndCaseControlPriors() throws Exception {
        String xy = "signal\tvariant\tbeta\tse\n";
        var dir = check(xy+"q\tv1\t0.6\t0.3\n",xy+"c\tv1\t-0.4\t0.2\n",0,
                "--left-type","quant","--left-sdy","2","--right-type","cc","--h4","0");
        var row = Files.readAllLines(dir.resolve("pairs.tsv")).get(1).split("\t");
        assertEquals(1e-4*Math.exp(1)/Math.sqrt(2),Double.parseDouble(row[8])/Double.parseDouble(row[7]),1e-15);
        assertEquals(Double.parseDouble(row[8]),Double.parseDouble(row[9]),1e-15);
        assertEquals(0,Double.parseDouble(row[10]));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("one variant"));
    }

    @Test void rejectsMalformedDataAndSkipsMissingInputs() throws Exception {
        check(null,R,3);
        for (String bad : List.of(L+"a\tv1\t2\n",H,H+"a\tnull\t0\n",H+"a\tv1\tNaN\n",H+"a\tv1\t-1000000\n"))
            check(bad,R,2);
        check("signal\tvariant\tbeta\tse\nq\tv1\t0.6\t0\n",R,2,"--left-type","quant");
        check(L,R,2,"--left-sdy","1");
        check(L,R,2,"--p1","0");
        check(L,R,2,"--p12","0.1");
        check(L,R,2,"--overlap","1.1");
        check(L,R,2,"--h4-rule","gg");
    }
}
