/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class StareCliTest {
    @TempDir Path root;
    List<String[]> run(int status,String op,String text) throws Exception {
        Path input=root.resolve("data.tsv.gz"), dest=root.resolve("out");
        if (text!=null) try (var out=new GZIPOutputStream(Files.newOutputStream(input))) {
            out.write(text.getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        var bytes=new ByteArrayOutputStream();
        var log=new PrintStream(bytes);
        assertEquals(status,StareCli.run(new String[]{op,"--input",input.toString(),"--out",dest.toString()},
                log,log),bytes.toString());
        if (status!=0) {
            String marker=status==3 ? "SKIP3" : "FAIL2";
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
            assertTrue(bytes.toString().contains(marker));
            assertFalse(Files.exists(dest.resolve("summary.tsv")));
            assertFalse(Files.exists(dest.resolve(op+".tsv")));
            return List.of();
        }
        return Files.readAllLines(dest.resolve(op+".tsv")).stream().skip(1).map(s->s.split("\t")).toList();
    }

    int count(String key) throws Exception {
        for (String line:Files.readAllLines(root.resolve("out/summary.tsv"))) {
            String[] row=line.split("\t");
            if (row[0].equals(key)) return Integer.parseInt(row[1]);
        }
        throw new AssertionError(key);
    }

    private static final String PAIR="stratum_id\tleft_id\tright_id\tsite_id\tcount\t";
    private static final String DIST=PAIR+"distance\n";
    private static final String CONTACT=PAIR+"contact\n";
    private static final String BENCH="id\tnVariantsOverlappingEnhancers\tnVariantsTotal\t"+
            "nCommonVariantsOverlappingEnhancers\tnCommonVariantsTotal\trecall\tenrichment\n";

    private static void close(double expected,String[] row,int col) {
        assertEquals(expected,Double.parseDouble(row[col]),1e-13);
    }

    @Test void contactsAcrossLeftGroupsThenWithinRightGroups() throws Exception {
        var rows=run(0,"contact",CONTACT+
                "s\ta\tA\t1\t12\t1\ns\ta\tB\t1\t12\t2\ns\tb\tA\t2\t10\t1\n"+
                "s\ta\tA\t2\t12\t3\ns\tb\tA\t1\t10\t1\n");
        assertEquals(3,rows.size());
        String[] a=rows.get(0);
        assertEquals("NA",a[5]);
        close(2,a,6);
        close(100,a,7);
        close(4,a,8);
        close(6,a,9);
        close(20,a,10);
        close(30,a,11);
        close(2.0/3,a,12);
        close(1,rows.get(1),12);
        close(50,rows.get(2),7);
        close(1.0/3,rows.get(2),12);
        assertEquals(5,count("rows"));
        assertEquals(3,count("included"));
    }

    @Test void distanceFloorAndSeparateStrata() throws Exception {
        var rows=run(0,"distance",DIST+"x\ta\tA\t1\t1\t0\nx\tb\tA\t1\t1\t5000\n"+
                "x\tc\tA\t1\t1\t10000\ny\ta\tA\t1\t2\t5000000\n");
        close(.0002,rows.get(0),6);
        close(.4,rows.get(0),12);
        close(.4,rows.get(1),12);
        close(.2,rows.get(2),12);
        close(1,rows.get(3),12);
        assertEquals(2,count("strata"));
        assertEquals(4,count("left_groups"));
        assertEquals(2,count("right_groups"));
    }

    @Test void preserveAllSitesOfIncludedPair() throws Exception {
        var row=run(0,"distance",DIST+"s\ta\tA\t1\t12\t4990000\ns\ta\tA\t2\t12\t5010000\n").get(0);
        close(5000000,row,5);
        close(6,row,8);
        close(1,row,12);
    }

    @Test void zeroGroupsAndInactivePairs() throws Exception {
        var rows=run(0,"contact",CONTACT+"s\ta\tA\t1\t0\t3\ns\tb\tA\t1\t1\t0\n"+
                "s\tc\tC\t1\t6\t1\ns\tb\tC\t1\t1\t0\n");
        assertEquals("NA",rows.get(0)[12]);
        assertEquals("zero_denominator",rows.get(1)[13]);
        assertEquals("included",rows.get(2)[13]);
        close(0,rows.get(3),12);
        assertEquals("zero_activity",rows.get(3)[13]);
        assertEquals(1,count("zero_contact_groups"));
        assertEquals(1,count("zero_denominator_groups"));
        assertEquals(1,count("included"));
    }

    @Test void upstreamSinglePrecisionCount() throws Exception {
        var row=run(0,"contact",CONTACT+"s\ta\tA\t1\t16777217\t1\n").get(0);
        assertEquals("16777217",row[3]);
        close(16777216,row,8);
        assertEquals(1,count("rounded_counts"));
    }

    @Test void publishedThresholdAndDiscordantSummary() throws Exception {
        var rows=run(0,"benchmark",BENCH+"a\t3675\t17282\t1078565\t19493220\t0.212648998958454\t3.84326741501617\n"+
                "b\t1\t10\t1\t20\t.2\t1\n");
        assertEquals("matched",rows.get(0)[12]);
        close(.212648998958454,rows.get(0),1);
        close(3.84326741501617,rows.get(0),2);
        close(3.73457101626796,rows.get(0),4);
        close(.218749510456381,rows.get(0),9);
        assertEquals("different",rows.get(1)[12]);
        close(-.1,rows.get(1),10);
        close(1,rows.get(1),11);
        assertEquals(1,count("matched"));
    }

    @Test void missing() throws Exception { run(3,"distance",null); }
    @Test void empty() throws Exception { run(2,"contact",CONTACT); }

    @ParameterizedTest
    @ValueSource(strings={"NA a A 1 1 1000","s . A 1 1 200","s a NA 1 1 200","s a A NA 1 200",
            "s a A 1 -1 2","s a A 1 2 2.5","s a A 1 2 -1","s a A 1 2 5000001",
            "s a A 1 2 1\ns a A 1 2 2","s a A 1 2 1\ns a B 1 3 1","s a A 1 2 1\ns b A 2 2 2"})
    void invalidMeasurements(String text) throws Exception { run(2,"distance",DIST+text.replace(' ','\t')+"\n"); }

    @ParameterizedTest
    @ValueSource(strings={"-1","NaN","NA","Infinity","no","1e-322"})
    void invalidWeights(String text) throws Exception {
        run(2,"contact",CONTACT+"s\ta\tA\t1\t1\t"+text+"\ns\ta\tB\t2\t1\t2\n");
    }

    @ParameterizedTest
    @ValueSource(strings={"a 0 2 3 4 0 1","a 2 2 0 4 0 1","a 3 2 1 4 0 1","a 2 2 5 4 0 1",
            "a 1 2 3 4 -1 1","a 1 2 3 4 0 -1","a 1 2 3 4 0 1\na 1 2 3 4 0 1"})
    void invalidAggregates(String text) throws Exception {
        run(2,"benchmark",BENCH+text.replace(' ','\t')+"\n");
    }
}
