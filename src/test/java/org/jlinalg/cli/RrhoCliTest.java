/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class RrhoCliTest {
    @TempDir Path temp;
    private static final String HEADER = "Celltype\tGenename\tFDR\tlog2FC\n";
    private static final String A = "X\ta\t0\t2\nX\tb\t.1\t1\nX\tc\t.2\t-2\nX\td\t.01\t-1\n";
    private static final String B = "X\tc\t.1\t2\nX\tb\t.1\t1\nX\ta\t.2\t-2\nX\td\t.01\t-1\n";

    private Path compare(int code,String a,String b,int step) throws Exception {
        var x = temp.resolve("x.tsv");
        if (a != null) Files.writeString(x,HEADER+a);
        var y = Files.writeString(temp.resolve("y.tsv"),HEADER+b);
        var result = temp.resolve("result");
        var err = new ByteArrayOutputStream();
        int status = RrhoCli.run(new String[]{"compare","--ptsd",x.toString(),"--mdd",y.toString(),
                "--celltype","X","--step",Integer.toString(step),"--out",result.toString()},System.out,new PrintStream(err));
        assertEquals(code,status,err.toString());
        assertTrue(Files.exists(result.resolve("WARNINGS.md")));
        if (code!=0) {
            assertFalse(Files.exists(result.resolve("grid.tsv")));
            assertFalse(Files.exists(result.resolve("maps.svg")));
            assertTrue(err.toString().contains(code==3 ? "SKIP3" : "FAIL2"));
        }
        return result;
    }

    @Test void exactSourcePopulation() throws Exception {
        assertEquals(Math.log10(5),RrhoCli.enrichment(4,1,1,1),1e-13);
        assertEquals(0,RrhoCli.enrichment(4,1,1,0));
        assertTrue(Double.isFinite(RrhoCli.enrichment(20000,10000,10000,10000)));
    }
    @Test void fisherIsSignedPositiveForEnrichment() {
        assertEquals(Math.log10(8),RrhoCli.logOdds(4,1,1,1),1e-14);
        assertEquals(Math.log10(.75),RrhoCli.logOdds(4,1,1,0),1e-14);
    }
    @Test void floorBeforeIntersection() throws Exception {
        Path d=compare(0,A+"X\txOnly\t.0001\t1\nY\ta\t.000001\t1\n",B,1);
        String[] columns = Files.readAllLines(d.resolve("ranks.tsv")).get(1).split("\t");
        assertEquals("a",columns[2]);
        assertEquals(1e-4,Double.parseDouble(columns[4]));
        assertEquals(8,Double.parseDouble(columns[6]));
        assertEquals(List.of("list\tgene","PTSD\txOnly"),Files.readAllLines(d.resolve("excluded.tsv")));
        assertEquals(9,Files.readAllLines(d.resolve("maxima.tsv")).size());
        var doc = DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(d.resolve("maps.svg").toFile());
        assertEquals(2,doc.getElementsByTagName("image").getLength());
    }
    @Test void reversedThresholdAndInclusiveTails() throws Exception {
        Path d=compare(0,A,B,1);
        var grid=Files.readAllLines(d.resolve("grid.tsv"));
        assertEquals(17,grid.size());
        assertTrue(grid.get(1).startsWith("1\t1\t1\t1\tuu\t0\t"));
        String[] row=grid.get(4).split("\t");
        assertEquals("du",row[4]);
        assertEquals("true",row[7]);
        assertEquals("1",row[8]);
        assertEquals("0",row[9]);
        assertEquals("0.0",row[10]);
    }
    @Test void tiedScoresRetainInputOrder() throws Exception {
        Path d=compare(0,A.replace("0\t2",".1\t1"),B,1);
        var r=Files.readAllLines(d.resolve("ranks.tsv"));
        assertTrue(r.get(1).startsWith("PTSD\t1\ta\t"));
        assertTrue(r.get(2).startsWith("PTSD\t2\tb\t"));
    }
    @Test void missing() throws Exception { compare(3,null,B,1); }
    @Test void closeStepRequired() throws Exception { compare(2,A,B,20); }
    @Test void invalidProbability() throws Exception { compare(2,A+"X\tz\t2\t1\n",B,1); }
    @Test void noPositiveFdr() throws Exception { compare(2,"X\ta\t0\t1\nX\tb\t0\t-1\n",B,1); }
    @Test void noCommonGenes() throws Exception { compare(2,"X\tx\t1\t1\nX\ty\t.5\t-1\n",B,1); }
    @Test void noSelectedRows() throws Exception { compare(2,A.replace("X","Y"),B,1); }
    @Test void duplicate() throws Exception { compare(2,A+"X\ta\t.3\t1\n",B,1); }
    @Test void invalidNumeric() throws Exception { compare(2,A,B+"X\tx\t.3\tInf\n",1); }
    @Test void oneSign() throws Exception { compare(2,A.replace("-",""),B,1); }
}
