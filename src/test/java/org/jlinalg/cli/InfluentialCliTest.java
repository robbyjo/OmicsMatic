/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class InfluentialCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages=new ByteArrayOutputStream();

    private int run(String operation,String graph,String... extra) throws IOException {
        var path=dir.resolve("in.tsv");
        if (graph!=null) Files.writeString(path,"from\tto"+graph);
        var args=new ArrayList<>(List.of(operation,"--edges",path.toString(),"--out",dir.resolve("out").toString()));
        Collections.addAll(args,extra);
        var log=new PrintStream(messages);
        return InfluentialCli.run(args.toArray(String[]::new),log,log);
    }
    private String text(String file) throws IOException { return Files.readString(dir.resolve("out").resolve(file)); }

    @Test void directedAndIsolate() throws IOException {
        var v=Files.writeString(dir.resolve("v.tsv"),"name\nA\nB\nC\nD\nE\nF\nG\n");
        assertEquals(0,run("directed","\nA\tB\nA\tC\nB\tD\nD\tA\nB\tE\nB\tC\nC\tE\nA\tF\n",
                "--vertices",v.toString(),"--distance","2"));
        var rows=text("centrality.tsv").lines().toList();
        assertEquals(8,rows.size());
        String[] a=rows.get(1).split("\t");
        assertEquals("A",a[0]);
        assertEquals(1,Double.parseDouble(a[2]));
        assertEquals(2,Double.parseDouble(a[3]));
        assertEquals(4./3,Double.parseDouble(a[4]),1e-12);
        assertEquals(7./6,Double.parseDouble(a[5]),1e-12);
        assertEquals(-2,Double.parseDouble(a[7]));
        assertEquals(100,Double.parseDouble(a[9]),1e-12);
        assertEquals(91.02115,Double.parseDouble(rows.get(2).split("\t")[9]),1e-5);
        assertTrue(rows.get(7).startsWith("G\t0.0\t0.0\t0.0\t0.0\tNaN\t0.0"));
        assertTrue(text("WARNINGS.md").contains("ClusterRank"));
    }

    @Test void splitShortestPaths() throws IOException {
        assertEquals(0,run("directed","\nA\tB\nA\tC\nB\tD\nC\tD\n"));
        var rows=text("centrality.tsv").lines().toList();
        assertEquals(0.5,Double.parseDouble(rows.get(2).split("\t")[6]));
        assertEquals(0.5,Double.parseDouble(rows.get(3).split("\t")[6]));
    }

    @Test void regularGraphRetainsNaNs() throws IOException {
        assertEquals(0,run("directed","\nA\tB\nB\tC\nC\tA\n"));
        assertTrue(text("centrality.tsv").lines().skip(1).allMatch(x->x.endsWith("\tNaN\tNaN")));
        assertTrue(text("WARNINGS.md").contains("positive component is constant"));
    }

    @Test void constructorPreservesRepeatedEdgesAndAttributes() throws IOException {
        String graph="\ttag\nA\tC\tx\nA\tC\ty\nB\tB\tz\n";
        assertEquals(0,run("construct",graph));
        assertEquals("from\tto"+graph,text("edges.tsv"));
        assertEquals("name\nA\nB\nC\n",text("vertices.tsv"));
        assertFalse(Files.exists(dir.resolve("out/centrality.tsv")));
    }

    private void failure(String graph,String... extra) throws IOException {
        assertEquals(2,run("directed",graph,extra));
        assertTrue(messages.toString().contains("FAIL2"));
        assertFalse(Files.exists(dir.resolve("out/edges.tsv")));
        assertFalse(Files.exists(dir.resolve("out/centrality.tsv")));
    }

    @Test void duplicateArc() throws IOException {failure("\nX\tY\nX\tY\n");}
    @Test void selfLoop() throws IOException {failure("\nX\tY\nY\tY\n");}
    @Test void weightedGraph() throws IOException {failure("\tweight\nX\tY\t1.5\n");}
    @Test void zeroDistance() throws IOException {failure("\nX\tY\n","--distance","0");}
    @Test void missingFile() throws IOException {
        assertEquals(3,run("directed",null));
        assertTrue(text("WARNINGS.md").contains("SKIP3"));
        assertTrue(messages.toString().contains("Restore"));
    }
}
