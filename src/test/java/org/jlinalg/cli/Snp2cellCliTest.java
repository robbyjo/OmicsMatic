/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Snp2cellCliTest {
    @TempDir Path tmp;
    private static final String SCORES="x\t1\t3\ny\t3\t1\n";
    private static final String EDGES="x\ty\t1\n";

    private Path check(String name,String scores,String edges,int exit) throws IOException {
        Path out=tmp.resolve(name);
        Path s=Files.writeString(tmp.resolve(name+".nodes"),"node\tgwas\tmarker\n"+scores);
        Path e=tmp.resolve(name+".edges");
        if (edges!=null) Files.writeString(e,"source\ttarget\tweight\n"+edges);
        var errors=new ByteArrayOutputStream();
        int code=Snp2cellCli.run(new String[]{"propagate","--scores",s.toString(),"--edges",e.toString(),
                "--permutations","100","--seed","42","--out",out.toString()},System.out,new PrintStream(errors));
        assertEquals(exit,code,errors.toString());
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+exit));
        if (exit!=0) {
            assertTrue(errors.toString().contains(exit==3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(out.resolve("results.tsv")));
        }
        return out;
    }

    @Test void danglingNodesAndStrictTies() throws Exception {
        Path a=check("a",SCORES,"",0);
        Path b=check("b",SCORES,"x\ty\t0\n",0);
        var lines=Files.readAllLines(a.resolve("results.tsv"));
        assertEquals(lines,Files.readAllLines(b.resolve("results.tsv")));
        String[] row=lines.get(1).split("\t");
        assertEquals("x",row[0]);
        assertEquals(.25,Double.parseDouble(row[1]),1e-12);
        assertEquals(.75,Double.parseDouble(row[5]),1e-12);
        assertEquals(0,Double.parseDouble(row[6]));
        assertEquals(0,Double.parseDouble(row[7]));
        assertEquals(row[4],row[9]);
        assertEquals("ok",row[10]);
        assertEquals(0,Double.parseDouble(lines.get(2).split("\t")[2]));
    }

    @Test void directionAndPersonalizedDanglingMass() throws Exception {
        Path a=check("a",SCORES,EDGES,0);
        String[] row=Files.readAllLines(a.resolve("results.tsv")).get(1).split("\t");
        assertEquals(.25/(1+.85*.25),Double.parseDouble(row[1]),2e-6);
        assertEquals(.75/(1+.85*.75),Double.parseDouble(row[5]),2e-6);
    }

    @Test void warnsOnZeroVarianceWithoutChangingP() throws Exception {
        Path p=check("constant","x\t1\t1\ny\t1\t1\n","",0);
        String[] row=Files.readAllLines(p.resolve("results.tsv")).get(1).split("\t");
        assertEquals(0,Double.parseDouble(row[2]));
        assertEquals("NaN",row[4]);
        assertEquals("NaN",row[9]);
        assertEquals("undefined_z",row[10]);
        assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("zero permutation variance"));
    }

    @Test void rejectsBadInputs() throws Exception {
        check("unknown",SCORES,"x\tz\t1\n",2);
        check("duplicate",SCORES,EDGES+EDGES,2);
        check("node",SCORES+SCORES,EDGES,2);
        check("negative",SCORES,"x\ty\t-1\n",2);
        check("nan",SCORES.replace("1","NaN"),EDGES,2);
        check("zero","x\t1\t0\ny\t1\t0\n",EDGES,2);
        check("missing",SCORES,null,3);
    }
}
