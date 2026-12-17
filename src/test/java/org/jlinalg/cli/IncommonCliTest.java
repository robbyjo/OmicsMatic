/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class IncommonCliTest {
    @TempDir Path dir;

    private Path check(int expected, String... args) throws Exception {
        Path out = dir.resolve("out");
        var options = new ArrayList<>(List.of(args));
        options.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected, IncommonCli.run(options.toArray(String[]::new),log,log), bytes::toString);
        }
        assertTrue(Files.exists(out.resolve("analysis-status.json")));
        if (expected != 0) {
            assertTrue(bytes.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private Path fit(int rc, String data, String prior, String... options) throws Exception {
        Path counts=dir.resolve("counts.tsv");
        if (data!=null) Files.writeString(counts,"sample\tmutation\tDP\tNV\n"+data);
        Path states=Files.writeString(dir.resolve("prior.tsv"),"mutation\tk\tm\tn\n"+prior);
        var args=new ArrayList<>(List.of("fit","--counts",counts.toString(),"--prior",states.toString(),
                "--purity","0.5","--purity-error",Double.toString(Math.sqrt(0.05)),
                "--alpha-eta","1","--beta-eta","1"));
        args.addAll(List.of(options));
        return check(rc,args.toArray(String[]::new));
    }

    @Test void integratesOneStateWithAllReadsAlternate() throws Exception {
        Path out=fit(0,"A\tv\t2\t2\n","v\t1\t1\t3\n","--k-max","1");
        String[] row=Files.readAllLines(out.resolve("sample.tsv")).get(1).split("\t");
        // Independent R integration of p^3*(1-p)/(3-p)^3, E[eta | p,data] = 3/(3-p).
        assertEquals(0.70513186327342,Double.parseDouble(row[2]),1e-10);
        assertEquals(1.31410073502996,Double.parseDouble(row[4]),1e-10);
        assertEquals("A\tv\t1\t1\t1.0",Files.readAllLines(out.resolve("calls.tsv")).get(1));
    }

    @Test void resolvesUnorderedPriorAndZeroAlternateReads() throws Exception {
        Path out=fit(0,"A\tv\t20\t0\n","v\t2\t2\t2\nv\t1\t1\t3\nv\t2\t1\t4\n","--k-max","2");
        var states=Files.readAllLines(out.resolve("states.tsv"));
        assertEquals(4,states.size());
        assertTrue(states.get(1).startsWith("A\tv\t1\t1\t"));
        assertEquals(1,states.stream().skip(1).mapToDouble(s->Double.parseDouble(s.split("\t")[4])).sum(),1e-12);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("quadrature"));
    }

    @Test void missingCountsSkip() throws Exception { fit(3,null,"v\t1\t1\t3\n"); }
    @Test void inconsistentDepthFails() throws Exception { fit(2,"A\tv\t3\t4\n","v\t1\t1\t3\n"); }
    @Test void incompletePriorFails() throws Exception { fit(2,"A\tv\t3\t2\n","v\t1\t1\t3\n"); }
    @Test void duplicatePriorFails() throws Exception {
        fit(2,"A\tv\t3\t2\n","v\t1\t1\t3\nv\t1\t1\t3\n","--k-max","1");
    }
    @Test void mixedSamplesFail() throws Exception {
        fit(2,"A\tv\t3\t2\nB\tw\t3\t2\n","v\t1\t1\t1\nw\t1\t1\t1\n","--k-max","1");
    }
    @Test void unresolvedPeakFails() throws Exception {
        fit(2,"A\tv\t100000\t50000\n","v\t1\t1\t1\n","--k-max","1","--nodes","256");
    }
}
