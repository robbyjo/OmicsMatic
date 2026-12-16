/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IRangesCliTest {
    @TempDir Path tmp;
    private static final String P = "id\tstart\tend\n";
    private static final String G = "id\tseqnames\tstart\tend\tstrand\n";
    private Path input(String name, String data) throws Exception { return Files.writeString(tmp.resolve(name),data); }
    private int run(String op, String out, String... more) throws Exception {
        var args = new ArrayList<>(List.of(op,"--out",tmp.resolve(out).toString()));
        args.addAll(Arrays.asList(more));
        try (var sink = new PrintStream(OutputStream.nullOutputStream())) {
            return IRangesCli.run(args.toArray(String[]::new),sink,sink);
        }
    }
    private String contents(String dir, String file) throws Exception { return Files.readString(tmp.resolve(dir).resolve(file)); }

    @Test void centerUsesFloorForGrowthAndSupportsOddEvenAndEmptyRanges() throws Exception {
        Path p = input("q",P+"dyad\t100\t100\neven\t100\t101\nempty\t100\t99\n");
        assertEquals(0,run("resize","large","--input",p.toString(),"--fix","center","--width","160"));
        assertEquals(P+"dyad\t20\t179\neven\t21\t180\nempty\t20\t179\n",contents("large","ranges.tsv"));
        assertEquals(0,run("resize","empty","--input",p.toString(),"--fix","center","--width","0"));
        assertEquals(P+"dyad\t100\t99\neven\t101\t100\nempty\t100\t99\n",contents("empty","ranges.tsv"));
        assertEquals(0,run("resize","odd","--input",p.toString(),"--fix","center","--width","3"));
        assertEquals(P+"dyad\t99\t101\neven\t99\t101\nempty\t98\t100\n",contents("odd","ranges.tsv"));
    }

    @Test void genomicAnchorsHandleReverseStrandsAndAsymmetricPromoters() throws Exception {
        Path p=input("q",G+"x\tc\t10\t20\t-\nx\tc\t10\t20\t+\nx\tc\t10\t20\t*\n");
        assertEquals(0,run("resize","start","--input",p.toString(),"--width","4"));
        assertEquals(G+"x\tc\t17\t20\t-\nx\tc\t10\t13\t+\nx\tc\t10\t13\t*\n",contents("start","ranges.tsv"));
        assertEquals(0,run("resize","end","--input",p.toString(),"--width","4","--fix","end","--ignore-strand","true"));
        assertTrue(contents("end","ranges.tsv").contains("x\tc\t17\t20\t+"));
        assertEquals(0,run("promoters","win","--input",p.toString(),"--upstream","5","--downstream","2"));
        assertEquals(G+"x\tc\t19\t25\t-\nx\tc\t5\t11\t+\nx\tc\t5\t11\t*\n",contents("win","ranges.tsv"));
        Path sizes=input("s","seqnames\tlength\nc\t22\n");
        assertEquals(0,run("promoters","bounded","--input",p.toString(),"--upstream","5","--downstream","2","--seqlengths",sizes.toString()));
        assertEquals(G+"x\tc\t5\t11\t+\nx\tc\t5\t11\t*\n",contents("bounded","ranges.tsv"));
        assertTrue(contents("bounded","WARNINGS.md").contains("Dropped 1"));
    }

    @Test void insertionOverlapAndSubsetPreserveEveryMatchingQueryAndInputOrdinal() throws Exception {
        Path q=input("q",P+"dup\t11\t10\ndup\t11\t10\nno\t30\t30\n");
        Path s=input("s",P+"a\t10\t10\nb\t10\t11\nc\t11\t10\nd\t11\t11\nb\t10\t11\n");
        assertEquals(0,run("overlaps","base","--query",q.toString(),"--subject",s.toString()));
        assertEquals("query_index\tsubject_index\tquery_id\tsubject_id\toverlap_width\n"
                +"1\t2\tdup\tb\t0\n1\t5\tdup\tb\t0\n2\t2\tdup\tb\t0\n2\t5\tdup\tb\t0\n",contents("base","hits.tsv"));
        assertEquals(P+"dup\t11\t10\ndup\t11\t10\n",contents("base","subset.tsv"));
        assertEquals("query_index\tquery_id\thits\n1\tdup\t2\n2\tdup\t2\n3\tno\t0\n",contents("base","counts.tsv"));
        // Genuine IRanges query [11,10] versus [10,10], [10,11], [11,10], [11,11], [10,11].
        for (var pair : List.of(List.of("start","2"),List.of("end","2"),List.of("equal","1"),List.of("within","5"))) {
            assertEquals(0,run("overlaps",pair.get(0),"--query",q.toString(),"--subject",s.toString(),"--type",pair.get(0)));
            assertEquals("1\tdup\t"+pair.get(1),Files.readAllLines(tmp.resolve(pair.get(0)+"/counts.tsv")).get(1));
        }
        assertEquals(0,run("overlaps","adj","--query",q.toString(),"--subject",s.toString(),"--maxgap","0"));
        assertTrue(contents("adj","counts.tsv").contains("1\tdup\t5"));
        assertEquals(0,run("overlaps","positive","--query",q.toString(),"--subject",s.toString(),"--minoverlap","1"));
        assertEquals(P,contents("positive","subset.tsv"));
    }

    @Test void genomicGroupingAndWildcardStrandRetainOriginalHitOrder() throws Exception {
        Path q=input("q",G+"q\tc1\t10\t11\t+\nq\tc1\t10\t11\t*\n");
        Path s=input("s",G+"z\tc1\t11\t12\t-\nw\tc1\t-1\t11\t*\nx\tc2\t10\t11\t+\n");
        assertEquals(0,run("overlaps","strands","--query",q.toString(),"--subject",s.toString()));
        assertEquals("query_index\tsubject_index\tquery_id\tsubject_id\toverlap_width\n"
                +"1\t2\tq\tw\t2\n2\t1\tq\tz\t1\n2\t2\tq\tw\t2\n",contents("strands","hits.tsv"));
        assertEquals(0,run("overlaps","both","--query",q.toString(),"--subject",s.toString(),"--ignore-strand","true"));
        assertEquals(5,Files.readAllLines(tmp.resolve("both/hits.tsv")).size());
    }

    @Test void extremaAndInvalidInputsHaveAtomicOutputAndDistinctSkip() throws Exception {
        Path high=input("q",P+"high\t2147483647\t2147483647\n");
        assertEquals(0,run("overlaps","ok","--query",high.toString(),"--subject",high.toString()));
        assertTrue(contents("ok","hits.tsv").contains("1\t1\thigh\thigh\t1"));
        assertEquals(2,run("overlaps","overflow","--query",high.toString(),"--subject",high.toString(),"--maxgap","0"));
        assertEquals(2,run("resize","badwidth","--input",high.toString(),"--width","2"));
        Path bad=input("bad",P+"wrong\t15\t13\n");
        assertEquals(2,run("resize","reversed","--input",bad.toString(),"--width","1"));
        Path empty=input("blank",P);
        assertEquals(0,run("resize","zerorows","--input",empty.toString(),"--width","0"));
        assertEquals(P,contents("zerorows","ranges.tsv"));
        assertEquals(3,run("resize","skip","--input",tmp.resolve("absent").toString(),"--width","1"));
        for(String dir : List.of("overflow","badwidth","reversed","skip")) {
            assertTrue(Files.exists(tmp.resolve(dir+"/WARNINGS.md")));
            assertFalse(Files.exists(tmp.resolve(dir+"/ranges.tsv")));
            assertFalse(Files.exists(tmp.resolve(dir+"/hits.tsv")));
        }
    }
}
