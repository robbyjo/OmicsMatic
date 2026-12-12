/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.jlinalg.stats.Alternative;
import org.jlinalg.stats.ScipyCorrelation;
import org.jlinalg.stats.ScipyCorrelation.Column;
import org.jlinalg.stats.ScipyCorrelation.Method;
import org.jlinalg.stats.ScipyCorrelation.Missing;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ScipyCorrelationTest {
    @TempDir Path temp;

    @Test void exactBetaAndAverageTiesUseDistinctSourceInference() {
        var a = new Column(new double[]{1,2,3}, Method.PEARSON);
        var b = new Column(new double[]{4,6,8}, Method.PEARSON);
        var pearson = ScipyCorrelation.test(a,b,Alternative.TWO_SIDED,Missing.PROPAGATE,"1.10.1");
        assertEquals(0.9999999999999998, pearson.statistic(), 2.3e-16);
        assertEquals(1.341575855250815e-8, pearson.probability(), 1e-13);
        var negative = new Column(new double[]{8,6,4}, Method.PEARSON);
        assertTrue(ScipyCorrelation.test(a,negative,Alternative.LESS,Missing.PROPAGATE,"1.10.0").probability() > 0.99);
        assertTrue(ScipyCorrelation.test(a,negative,Alternative.LESS,Missing.PROPAGATE,"1.10.1").probability() < 1e-7);
        assertEquals(0.9999999905136262, ScipyCorrelation.test(a,negative,Alternative.GREATER,Missing.PROPAGATE,"1.10.1").probability(), 1e-14);
        for (double scale : new double[]{1e250,1e-250}) {
            var x = new Column(new double[]{scale,-scale,scale/3,-scale/2}, Method.PEARSON);
            double r = ScipyCorrelation.test(x,x,Alternative.GREATER,Missing.PROPAGATE,"1.10.1").statistic();
            assertEquals(1, r, 1e-14);
        }
        var left = new Column(new double[]{1,2,2,4},Method.SPEARMAN);
        var right = new Column(new double[]{3,1,1,2},Method.SPEARMAN);
        var tied = ScipyCorrelation.test(left,right,Alternative.TWO_SIDED,Missing.PROPAGATE,"1.8.0");
        assertEquals(-1.0/3, tied.statistic(), 1e-14);
        assertEquals(2.0/3, tied.probability(), 1e-13);
    }

    @Test void missingAndTwoPointInputsRetainReleaseBehavior() {
        var x = new Column(new double[]{Double.NaN,2,2,2},Method.SPEARMAN);
        var y = new Column(new double[]{1,2,3,4},Method.SPEARMAN);
        assertTrue(Double.isNaN(ScipyCorrelation.test(x,y,Alternative.LESS,Missing.PROPAGATE,"1.10.0").statistic()));
        var masked = ScipyCorrelation.test(x,y,Alternative.TWO_SIDED,Missing.OMIT,"1.10.1");
        assertEquals(3, masked.n()); assertEquals(0, masked.statistic()); assertEquals(1, masked.probability());
        assertThrows(IllegalArgumentException.class, () -> ScipyCorrelation.test(x,y,Alternative.LESS,Missing.RAISE,"1.10.1"));
        for (Method method : Method.values()) {
            var c = new Column(new double[]{1,2},method);
            var d = new Column(new double[]{6,2},method);
            var fit = ScipyCorrelation.test(c,d,Alternative.GREATER,Missing.PROPAGATE,"1.10.1");
            assertEquals(-1,fit.statistic(),1e-14);
            if (method==Method.PEARSON) assertEquals(1,fit.probability()); else assertTrue(Double.isNaN(fit.probability()));
        }
    }

    @Test void dispatchPreservesPairDirectionsGroupsAndFailureStatuses() throws Exception {
        Path input=temp.resolve("matrix.tsv"), pairs=temp.resolve("pairs.tsv"), groups=temp.resolve("groups.tsv");
        Files.writeString(input,"sample\tAA\tNA\t02\ns1\t1\t3\t0\ns2\t2\t1\t1\ns3\t2\t1\t0\ns4\t4\t2\t3\n");
        Files.writeString(pairs,"feature_a\tfeature_b\nNA\tAA\n02\t02\n");
        Files.writeString(groups,"feature\tgroup\nNA\t1\n02\t2\nAA\t1\n");
        Path first=temp.resolve("explicit");
        assertEquals(0, run(input,first,"--pairs",pairs.toString()));
        var lines=Files.readAllLines(first.resolve("correlations.tsv"));
        assertTrue(lines.get(1).startsWith("NA\tAA\t4\t")); assertTrue(lines.get(2).startsWith("02\t02\t4\t"));
        Path second=temp.resolve("grouped");
        assertEquals(0,run(input,second,"--groups",groups.toString()));
        assertEquals(2,Files.readAllLines(second.resolve("correlations.tsv")).size());
        assertEquals(3,run(temp.resolve("absent"),temp.resolve("skip")));
        assertTrue(Files.readString(temp.resolve("skip/WARNINGS.md")).contains("SKIP3"));
        Files.writeString(pairs,"feature_a\tfeature_b\nAA\tNA\nabsent\t02\n");
        assertEquals(2,run(input,temp.resolve("fail"),"--pairs",pairs.toString()));
        assertFalse(Files.exists(temp.resolve("fail/correlations.tsv")));
    }

    @Test void p009IntervalUsesTheNotebookFisherTransform() throws Exception {
        Path input=temp.resolve("ages.tsv"),out=temp.resolve("p009");
        Files.writeString(input,"sample\tage\tx\na\t0\t1\nb\t1\t3\nc\t2\t0\nd\t3\t2\n");
        try(var stream=new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(0,JLinAlgCli.run(new String[]{"scipy-stats","correlate","--matrix",input.toString(),
                    "--method","pearson","--reference-version","1.8.0","--p009-confidence","0.95",
                    "--out",out.toString(),"--no-config","--no-log"},stream,stream));
        }
        var rows=Files.readAllLines(out.resolve("correlations.tsv"));
        assertTrue(rows.get(0).endsWith("ci_low\tci_high"));
        var v=rows.get(1).split("\\t");
        assertEquals(-Math.tanh(1.959963984540054),Double.parseDouble(v[5]),1e-13);
        assertEquals(Math.tanh(1.959963984540054),Double.parseDouble(v[6]),1e-13);
    }

    private int run(Path input,Path out,String... more) {
        var args=new ArrayList<>(List.of("scipy-stats","correlate","--matrix",input.toString(),
                "--method","spearman","--out",out.toString(),"--no-config","--no-log"));
        args.addAll(List.of(more));
        try(var stream=new PrintStream(new ByteArrayOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new),stream,stream);
        }
    }
}
