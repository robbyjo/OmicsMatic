/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class AtlasCellsCliTest {
    @TempDir Path tmp;
    String file(String content) throws Exception {
        return Files.writeString(Files.createTempFile(tmp,"cells",".tsv"),content).toString();
    }
    Path check(int code,String... argv) throws Exception {
        var args = new ArrayList<>(List.of(argv));
        Path out = tmp.resolve("result");
        args.add("--out");
        args.add(out.toString());
        var log = new ByteArrayOutputStream();
        int rc = AtlasCellsCli.run(args.toArray(String[]::new),System.out,new PrintStream(log));
        assertEquals(code,rc,log.toString());
        if (rc!=0) {
            assertTrue(log.toString().contains(rc==3?"SKIP3":"FAIL2"));
            assertTrue(Files.exists(out.resolve("WARNINGS.md")));
            assertFalse(Files.exists(out.resolve("inputs")));
            for (String name : List.of("degree.tsv","means.tsv","points.tsv","annotated.tsv","barcodes.tsv"))
                assertFalse(Files.exists(out.resolve(name)));
        }
        return out;
    }
    private static final String CELLS = "cell\tcelltype_level2\tAreaShape_Area\nA\tB\t2\nB\tT\t4\nC\tB\t6\n";
    private static final String EXPR = "cell\ty\tx\nC\t6\t1\nA\t2\t5\nB\t7\t-1\n";
    private static final String EDGES = "from\tto\nA\tA\nA\tB\nA\tB\nC\tA\n";
    private Path summarize(int rc,String expr,String edges) throws Exception {
        return check(rc,"summarize","--cells",file(CELLS),"--hits",file(edges),"--exprs",file(expr),
                "--markers",file("marker\tmarker_class\nx\ttype\ny\tother\n"));
    }
    @Test void matchesIdsAndCountsEveryDirectedHit() throws Exception {
        Path out = summarize(0,EXPR,EDGES);
        var rows = Files.readAllLines(out.resolve("degree.tsv"));
        assertEquals(List.of("A\tB\t3","B\tT\t0","C\tB\t1"),rows.subList(1,4));
        assertEquals("B\t2\t4.0\t2.0",Files.readAllLines(out.resolve("spatial.tsv")).get(1));
        var markers = Files.readAllLines(out.resolve("means.tsv"));
        assertEquals(List.of("B\tx\t3.0","T\tx\t-1.0"),markers.subList(1,3));
    }
    @Test void emptyGraphStillReportsIsolates() throws Exception {
        var out = summarize(0,EXPR,"from\tto\n");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("zero outgoing"));
    }
    @Test void unknownTarget() throws Exception { summarize(2,EXPR,EDGES+"A\tZ\n"); }
    @Test void repeatedCell() throws Exception { summarize(2,EXPR+"C\t2\t3\n",EDGES); }
    @Test void incompleteExpression() throws Exception { summarize(2,EXPR.replace("B\t7\t-1\n",""),EDGES); }
    @Test void nonfinite() throws Exception { summarize(2,EXPR.replace("-1","NaN"),EDGES); }
    @Test void selectsStudiesForCasesOnly() throws Exception {
        String cells = "cell\tstudy\torgan_unified\tdisease\nA\tOther\tileum\tcontrol\nB\tOther\tileum\tpediatric_IBD\n"
                +"C\tKong2023\tileum\tcrohns_disease\nD\tOther\tduodenum\tcontrol\nE\tMartin2019\tcolon\tcontrol\n";
        var out = check(0,"trajectory","--cells",file(cells));
        var rows = Files.readAllLines(out.resolve("barcodes.tsv"));
        assertEquals(4,rows.size());
        assertTrue(rows.get(1).startsWith("A\tileum_control\t"));
        assertTrue(rows.get(2).startsWith("C\tileum_cd\t"));
        assertTrue(rows.get(3).startsWith("D\tduodenum_control\t"));
    }
    @Test void preservesFirstMatchOrderUnknownsAndDuplicates() throws Exception {
        var out = check(0,"symbols","--mapping",file("ENSEMBL\tSYMBOL\nENS1\tB\nENS1\tA\nENS3\tNA\n"),
                "--dge",file("gene\tstat\nENS1\t2\nENS1.1\t3\nENS1\t4\nENS3\t5\n"));
        assertEquals(List.of("gene\tstat\tensembl","B\t2\tENS1","Unknown\t3\tENS1.1","B\t4\tENS1","Unknown\t5\tENS3"),
                Files.readAllLines(out.resolve("annotated.tsv")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("first match"));
    }
    @Test void noMapOverlap() throws Exception {
        check(2,"symbols","--mapping",file("ENSEMBL\tSYMBOL\nENS1\tX\n"),"--dge",file("gene\nENS2\n"));
    }
    @Test void missingR() throws Exception {
        check(3,"trajectory","--sce",file("placeholder"),"--rscript",tmp.resolve("missing").toString());
    }
    @Test void malformedDensity() throws Exception {
        check(2,"volcano","--counts",file("Location\tcelltype\tgroup1_counts\tgroup2_counts\tp\nA\tB\t2\t1\t-1\n"));
    }
}
