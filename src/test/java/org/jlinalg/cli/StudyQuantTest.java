/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class StudyQuantTest {
    @TempDir Path root;
    private Path run(int status,String op,String text,String... args) throws IOException {
        Path f=Files.writeString(root.resolve("data.tsv"),text);
        Path out=root.resolve(UUID.randomUUID().toString());
        List<String> flags=new ArrayList<>(List.of(op,"--input",f.toString(),"--out",out.toString()));
        flags.addAll(List.of(args));
        var bytes=new ByteArrayOutputStream();
        try (var log=new PrintStream(bytes)) {
            assertEquals(status,StudyStatsCli.run(flags.toArray(String[]::new),log,log),bytes.toString());
        }
        assertEquals(status==0,Files.isRegularFile(out.resolve("results.tsv")));
        if (status!=0) {
            assertTrue(bytes.toString().contains(status==3?"SKIP3":"FAIL2"));
            assertFalse(Files.exists(out.resolve("contrasts.tsv")));
            assertFalse(Files.exists(out.resolve("complete-1.tsv")));
        }
        return out;
    }
    private String data(int[][] counts) {
        var rows=new StringBuilder("id\tsite\tgroup\tx\ty\n");
        int id=0;
        for (int g=0;g<counts.length;g++) for (int s=0;s<counts[g].length;s++)
            for (int i=0;i<counts[g][s];i++)
                rows.append((++id)+"\tS"+s+"\t"+(g==0?"WT":"G"+g)+"\t"+s+"\t"+s+"\n");
        return rows.toString();
    }
    @Test void multinomialOddsAndCovariance() throws Exception {
        Path d=run(0,"multinom",data(new int[][]{{40,20,10},{20,20,30},{10,20,20}}));
        var coeff=Files.readAllLines(d.resolve("results.tsv"));
        assertEquals(7,coeff.size());
        var c=coeff.get(2).split("\t");
        assertArrayEquals(new String[]{"S1","S0","G1"},Arrays.copyOf(c,3));
        assertEquals(Math.log(2),Double.parseDouble(c[3]),1e-10);
        assertEquals(Math.sqrt(.175),Double.parseDouble(c[4]),1e-10);
        var pair=Files.readAllLines(d.resolve("contrasts.tsv")).get(3).split("\t");
        assertEquals("G2",pair[2]);
        assertEquals("G1",pair[3]);
        assertEquals(Math.log(2),Double.parseDouble(pair[4]),1e-10);
        assertEquals(.5,Double.parseDouble(pair[5]),1e-10);
        var prob=Files.readAllLines(d.resolve("fitted.tsv"));
        assertEquals(571,prob.size());
        assertEquals(4.0/7,Double.parseDouble(prob.get(1).split("\t")[2]),1e-10);
    }
    @Test void referenceTieAndBinary() throws Exception {
        String text=data(new int[][]{{6,6},{8,4}});
        run(2,"multinom",text);
        var a=run(0,"multinom",text,"--reference","S1");
        assertEquals(Math.log(2),Double.parseDouble(Files.readAllLines(a.resolve("results.tsv")).get(2).split("\t")[3]),1e-10);
        run(2,"multinom",text,"--reference","S8");
    }
    @Test void rejectNonidentifiableOrUnfinishedFit() throws Exception {
        String text=data(new int[][]{{8,3,4},{3,4,6}});
        run(2,"multinom",text,"--adjust","x,y");
        run(2,"multinom",text,"--adjust","x");
        run(2,"multinom",text,"--maxiter","1");
        run(2,"multinom",text,"--adjust","site");
        run(2,"multinom",data(new int[][]{{6,2},{2,0}}));
        run(2,"multinom",text+"1\tS1\tWT\t1\t1\n");
    }
    @Test void explicitHypothesisFamilyAndTies() throws Exception {
        String text="tumor\tgene\tsite\tgroup\tp\nA\tG\tX\tlow\t0.02\nA\tG\tY\tlow\t0.5\n"
                   +"A\tH\tX\tlow\t0.02\nB\tG\tX\tlow\t0.93\nA\tG\tX\thigh\t0.75\n";
        Path a=run(0,"multinom-adjust",text,"--across","sites");
        Path b=run(0,"multinom-adjust",text,"--across","genes");
        assertTrue(Files.readString(a.resolve("results.tsv")).contains("A\tG\tX\tlow\t0.02\tsites\t2\t0.04"));
        assertTrue(Files.readString(b.resolve("results.tsv")).contains("A\tG\tX\tlow\t0.02\tgenes\t2\t0.02"));
        run(2,"multinom-adjust",text);
        run(2,"multinom-adjust",text+"A\tG\tX\tlow\t0.2\n","--across","sites");
        run(2,"multinom-adjust",text.replace("0.02","-0.02"),"--across","genes");
    }
    @Test void imputationPreconditions() throws Exception {
        String text="id\ta\tb\n01\t1\t4\n02\t2\t2\n03\t3\t3\n04\t4\t1\n05\t5\t5\n06\tNA\t6\n";
        run(3,"mice",text,"--rscript",root.resolve("missing").toString());
        run(2,"mice",text,"--donors","6");
        run(2,"mice",text,"--imputations","1");
        run(2,"mice",text.replace("NA","NaN"));
        run(2,"mice",text.replace("NA","0"));
        run(2,"mice",text+"01\t3\t1\n");
    }
}
