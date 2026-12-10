/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class ScDistGenesCliTest {
    @TempDir Path dir;
    @Test void tiesOverlapAndSecondLevelAnnotationsMatchDataOrder() throws IOException {
        var f=Files.writeString(dir.resolve("g.tsv"),"cluster\tgene\tbeta.hat\nX\ta\t-1\nX\tb\t-1\nX\tc\t0\nX\td\t4\nX\te\t4\n");
        var names=Files.writeString(dir.resolve("names.tsv"),"gene\nA\nB\n");
        var out=dir.resolve("out");
        try (var sink=new PrintStream(OutputStream.nullOutputStream())) {
            assertEquals(0,ScDistGenesCli.run(new String[]{"--genes",f.toString(),"--cluster","X","--gene-names",names.toString(),
                    "--num-genes","3","--second-level","treated","--out",out.toString()},sink,sink));
        }
        var rows=Files.readAllLines(out.resolve("genes.tsv"));
        assertEquals(6,rows.size());
        assertTrue(rows.get(1).endsWith("\t1\t4\tup\tA"));
        assertTrue(rows.get(2).endsWith("\t2\t5\tup\tB"));
        assertTrue(rows.get(3).endsWith("\t3\t3\tdown\tA"));
        assertTrue(rows.get(4).endsWith("\t4\t1\tdown\tB"));
        assertTrue(rows.get(5).endsWith("\t5\t2\tdown\tA"));
        assertTrue(Files.readString(out.resolve("annotations.tsv")).contains("Lower in treated\t0.5\t-1.5"));
    }
    @Test void historicalZeroAndShortAssayKeepSourceSemantics() throws IOException {
        var f=Files.writeString(dir.resolve("g.tsv"),"cluster\tgene\tbeta.hat\nX\ta\t0\nX\tb\t-0.0\nX\tc\t0\n");
        try (var sink=new PrintStream(OutputStream.nullOutputStream())) {
            for (int n:new int[]{0,5}) {
                var out=dir.resolve("results"+n);
                assertEquals(0,ScDistGenesCli.run(new String[]{"--genes",f.toString(),"--cluster","X","--num-genes",String.valueOf(n),"--out",out.toString()},sink,sink));
                var rows=Files.readAllLines(out.resolve("genes.tsv"));
                assertTrue(rows.get(1).endsWith("\t1\t1\tdown\ta"));
                assertTrue(n==0 ? rows.get(2).endsWith("\tnormal\t") : rows.get(2).endsWith("\tdown\tb"));
            }
        }
    }
}
