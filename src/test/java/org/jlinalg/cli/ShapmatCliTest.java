/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class ShapmatCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream log=new ByteArrayOutputStream();
    private static final String TABLE="""
            sample\tcase\tf1\tf2
            v\t1\t-4\t0
            z\t1\t-3\t1
            a\t0\t20\t-1
            b\t1\t2\t0
            c\t1\t3\t1
            """;

    private int run(String table,String... extra) throws IOException {
        Path input=dir.resolve("input.tsv");
        if (table!=null) Files.writeString(input,table);
        var args=new ArrayList<>(List.of("cluster","--input",input.toString(),"--out",dir.resolve("out").toString()));
        Collections.addAll(args,extra);
        var stream=new PrintStream(log);
        return ShapmatCli.run(args.toArray(String[]::new),stream,stream);
    }

    private String read(String file) throws IOException { return Files.readString(dir.resolve("out").resolve(file)); }

    @Test void selectAfterFullCohortProjection() throws IOException {
        assertEquals(0,run(TABLE,"--clusters","2","--elbow","false"));
        var scores=read("scores.tsv").lines().toList();
        assertEquals(6,scores.size());
        assertTrue(scores.get(3).startsWith("a\t"));
        assertTrue(Double.parseDouble(scores.get(3).split("\t")[1])>16);
        var labels=read("clusters.tsv").lines().skip(1).map(s->s.split("\t")).toList();
        assertEquals(List.of("v","z","b","c"),labels.stream().map(v->v[0]).toList());
        assertEquals(List.of("1","1","2","2"),labels.stream().map(v->v[3]).toList());
        assertFalse(Files.exists(dir.resolve("out/elbow.tsv")));
    }

    @Test void completeCurve() throws IOException {
        var table=new StringBuilder("sample\tcase\tv\tw\n");
        for (int i=0;i<10;i++) table.append("s"+i+"\t1\t"+i+"\t"+i*i+"\n");
        assertEquals(0,run(table.toString(),"--scale","true","--elbow-seed","42"));
        var curve=read("elbow.tsv").lines().toList();
        assertEquals(11,curve.size());
        assertEquals(20,Double.parseDouble(curve.get(1).split("\t")[1]),1e-9);
        assertEquals(0,Double.parseDouble(curve.get(10).split("\t")[1]),1e-10);
        assertTrue(read("WARNINGS.md").contains("seed 42"));
    }

    private void reject(String rows,String... extra) throws IOException {
        assertEquals(2,run(rows,extra));
        assertTrue(log.toString().contains("FAIL2"));
        assertFalse(Files.exists(dir.resolve("out/clusters.tsv")));
    }
    @Test void needTenCasesForCurve() throws IOException {reject(TABLE);}
    @Test void invalidLabel() throws IOException {reject(TABLE.replace("a\t0","a\t2"),"--elbow","false");}
    @Test void duplicateId() throws IOException {reject(TABLE.replace("a\t0","v\t0"),"--elbow","false");}
    @Test void invalidAttribution() throws IOException {reject(TABLE.replace("20","NaN"),"--elbow","false");}
    @Test void insufficientCases() throws IOException {reject(TABLE,"--elbow","false","--clusters","5");}
    @Test void repeatedCaseScores() throws IOException {
        reject("sample\tcase\tv\tw\ns1\t1\t1\t1\ns2\t1\t1\t1\ns3\t0\t4\t2\n",
                "--elbow","false","--clusters","2");
    }
    @Test void constantFeatures() throws IOException {
        reject("sample\tcase\tv\tw\ns1\t1\t1\t1\ns2\t1\t1\t1\n","--elbow","false","--clusters","2");
    }
    @Test void missingInput() throws IOException {
        assertEquals(3,run(null));
        assertTrue(read("WARNINGS.md").contains("SKIP3"));
    }
}
