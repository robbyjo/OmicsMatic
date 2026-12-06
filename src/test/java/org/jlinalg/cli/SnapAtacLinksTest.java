/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class SnapAtacLinksTest {
    @TempDir Path tmp;

    @Test void estimatesTheUnpenalizedLogOddsAndResetsOnlyNegativeZPValues() throws Exception {
        double[] x = {0,0,0,0,1,1,1,1};
        var positive = SnapAtacBinomial.fit(x,new double[]{1,0,0,0,1,1,1,0});
        assertEquals(2*Math.log(3), positive.beta(), 1e-8);
        assertEquals(Math.sqrt(8.0/3), positive.se(), 1e-4);
        assertEquals(positive.beta()/positive.se(), positive.z());
        assertEquals(2*jdistlib.Normal.cumulative(positive.z(),0,1,false,false), positive.p(),1e-14);
        assertEquals(-Math.log10(positive.p()), positive.logP(), 1e-14);
        var negative = SnapAtacBinomial.fit(x,new double[]{0,1,1,1,0,0,0,1});
        assertEquals(-positive.beta(),negative.beta(),1e-8);
        assertEquals(1,negative.p());
        assertEquals(0,negative.logP());
    }

    @Test void selectsStrandAwareClosedRangesInSourceOrderAndJoinsExpressionByCell() throws Exception {
        Path feature = Files.writeString(tmp.resolve("features.tsv"),"feature\tchromosome\tstart\tend\tstrand\n"
                + "end\tchr1\t30\t35\t+\nzero\tchr1\t12\t15\t*\nfirst\tchr1\t5\t10\t*\n"
                + "wrong-strand\tchr1\t11\t12\t-\nother\t1\t11\t15\t+\n");
        Path cells = Files.writeString(tmp.resolve("cells.tsv"),"cell\na\nb\nc\nd\ne\nf\ng\nh\n");
        Path expr = Files.writeString(tmp.resolve("expr.tsv"),"cell\tG\nh\t1\ng\t1\nf\t1\ne\t1\nd\t0\nc\t0\nb\t0\na\t0\n");
        Path window = Files.writeString(tmp.resolve("windows.tsv"),"gene\tchromosome\tstart\tend\tstrand\nG\tchr1\t10\t30\t+\n");
        Path mtx = Files.writeString(tmp.resolve("cells.mtx"),"%%MatrixMarket matrix coordinate integer general\n5 8 10\n"
                + "1 1 1\n1 5 1\n1 6 1\n1 7 1\n3 2 1\n3 3 1\n3 4 1\n3 8 1\n4 1 1\n5 2 1\n");
        SnapAtacLinks.write(Map.of("features",feature.toString(),"cells",cells.toString(),"expression",expr.toString(),
                "windows",window.toString(),"matrix",mtx.toString()),tmp);
        var rows = Files.readAllLines(tmp.resolve("links.tsv"));
        assertEquals(3,rows.size());
        assertEquals("end",rows.get(1).split("\t")[1]);
        assertEquals(2*Math.log(3),Double.parseDouble(rows.get(1).split("\t")[6]),1e-8);
        assertEquals("first",rows.get(2).split("\t")[1]);
        assertEquals("1.0",rows.get(2).split("\t")[9]);
        assertEquals("G\tchr1\t10\t30\t+\t3\t2",Files.readAllLines(tmp.resolve("link-summary.tsv")).get(1));
    }

    @Test void p153PreservesCandidateOrderDuplicatesAndNegativeSlopeTwoSidedTests() throws Exception {
        Path f = Files.writeString(tmp.resolve("f"),"feature\tchromosome\tstart\tend\tstrand\nup\t1\t1\t1\t+\ndown\t2\t1000000\t1000000\t-\n");
        Path c = Files.writeString(tmp.resolve("c"),"cell\na\nb\nc\nd\ne\nf\ng\nh\n");
        Path x = Files.writeString(tmp.resolve("x"),"cell\tG\na\t0\nb\t0\nc\t0\nd\t0\ne\t1\nf\t1\ng\t1\nh\t1\n");
        Path p = Files.writeString(tmp.resolve("p"),"gene\tfeature\nG\tdown\nG\tup\nG\tdown\n");
        Path m = Files.writeString(tmp.resolve("matrix"),"%%MatrixMarket matrix coordinate pattern general\n2 8 8\n"
                + "1 1\n1 5\n1 6\n1 7\n2 2\n2 3\n2 4\n2 8\n");
        SnapAtacLinks.writePairs(Map.of("features",f.toString(),"cells",c.toString(),"expression",x.toString(),
                "pairs",p.toString(),"matrix",m.toString()),tmp);
        var rows = Files.readAllLines(tmp.resolve("links.tsv"));
        assertEquals(4,rows.size());
        String[] down = rows.get(1).split("\t"), up = rows.get(2).split("\t");
        assertEquals("down",down[1]);
        assertEquals("up",up[1]);
        assertEquals(-2*Math.log(3),Double.parseDouble(down[6]),1e-8);
        assertTrue(Double.parseDouble(down[9]) < .2);
        assertEquals(Double.parseDouble(up[9]),Double.parseDouble(down[9]),1e-12);
        assertEquals(rows.get(1),rows.get(3));
    }

    @Test void rejectsAliasedExpressionAndRecordsFractionalBinomialObservations() throws Exception {
        assertThrows(IOException.class, () -> SnapAtacBinomial.fit(new double[]{3,3,3,3},new double[]{0,0,1,1}));
        var fit = SnapAtacBinomial.fit(new double[]{0,0,1,1}, new double[]{0,.5,.5,1});
        assertTrue(fit.warnings().contains(SnapAtacBinomial.Warning.FRACTIONAL));
        assertTrue(fit.beta()>0);
    }
}
