/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class SeriationCliTest {
    @TempDir Path directory;

    private Path run(int expected, String data, String... extras) throws Exception {
        Path in = Files.writeString(directory.resolve("genes.tsv"),data);
        Path out = directory.resolve("result");
        var args = new ArrayList<>(List.of(extras.length==0 ? "order" : "trajectory",
                "--input",in.toString(),"--out",out.toString()));
        args.addAll(List.of(extras));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected,SeriationCli.run(args.toArray(String[]::new),log,log),bytes::toString);
        }
        if (expected!=0) {
            assertTrue(bytes.toString().contains(expected==3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(out.resolve("ordered.tsv")));
        }
        return out;
    }

    private static final String DATA = "gene\tc1\tc2\nC\t3\t3\nA\t0\t0\nD\t7\t7\nB\t1\t1\n";

    @Test void spectralAxisHasTwoOrientations() throws Exception {
        Path out = run(0,DATA);
        var rows = Files.readAllLines(out.resolve("ordered.tsv"));
        assertEquals("gene\tc1\tc2",rows.get(0));
        var ids = rows.subList(1,rows.size()).stream().map(x -> x.split("\t")[0]).toList();
        assertTrue(ids.equals(List.of("A","B","C","D")) || ids.equals(List.of("D","C","B","A")),ids::toString);
    }

    @Test void ambiguous() throws Exception { run(2,"gene\tc1\tc2\nA\t1\t1\nB\t1\t1\nC\t1\t1\n"); }
    @Test void duplicate() throws Exception { run(2,DATA.replace("B\t","C\t")); }
    @Test void nonfinite() throws Exception { run(2,DATA.replace("7","NaN")); }
    @Test void missingTimes() throws Exception {
        run(3,DATA,"--time",directory.resolve("missing").toString(),"--rscript","Rscript");
    }
    @Test void tooFewTimes() throws Exception {
        Path time = Files.writeString(directory.resolve("times.tsv"),"cell\tpseudotime\nc2\t2\nc1\t3\n");
        run(2,DATA,"--time",time.toString(),"--rscript","Rscript");
    }
}
