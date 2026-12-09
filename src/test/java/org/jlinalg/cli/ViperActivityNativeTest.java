/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import jdistlib.Normal;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ViperActivityNativeTest {
    @TempDir Path tmp;

    private Path input(String name,String text) throws IOException {
        return Files.writeString(tmp.resolve(name),text);
    }
    private int run(String op, String destination,String... options) {
        var args=new ArrayList<>(List.of(op,"--expression",tmp.resolve("expr").toString(),"--out",tmp.resolve(destination).toString()));
        args.addAll(Arrays.asList(options));
        try (var out=new PrintStream(OutputStream.nullOutputStream())) {
            return ViperActivityCli.run(args.toArray(String[]::new),out,out);
        }
    }
    private static double q(double p) {return Normal.quantile(p,0,1,true,false);}

    @Test void signedScoreTiesAndMissingTarget() throws Exception {
        input("expr","gene\ts1\ts2\na\t1\t2\nb\t2\t2\nc\t3\t5\nd\t4\tNA\n");
        var reg=input("reg","network\tregulator\ttarget\ttfmode\tlikelihood\nn\tR\ta\t-1\t1\nn\tR\td\t1\t1\n");
        assertEquals(0,run("area","out","--regulon",reg.toString(),"--minsize","2"));
        String[] line=Files.readAllLines(tmp.resolve("out/activity.tsv")).get(1).split("\t");
        assertEquals(q(.8)*Math.sqrt(2),Double.parseDouble(line[1]),1e-12);
        assertEquals(-q(1.5/4),Double.parseDouble(line[2]),1e-12);
        assertEquals(q(.8),Double.parseDouble(Files.readAllLines(tmp.resolve("out/enrichment.tsv")).get(1).split("\t")[1]),1e-12);
    }

    @Test void unsignedExtremesAndNegativeDirection() throws Exception {
        input("expr","gene\ts\na\t1\nb\t2\nc\t3\nd\t4\n");
        var reg=input("reg","network\tregulator\ttarget\ttfmode\tlikelihood\nn\tU\ta\t0\t1\nn\tU\td\t0\t1\nn\tN\ta\t1\t1\nn\tN\td\t-1\t1\n");
        assertEquals(0,run("area","out","--regulon",reg.toString(),"--minsize","2"));
        var lines=Files.readAllLines(tmp.resolve("out/activity.tsv"));
        assertEquals(q(.8)*Math.sqrt(2),Double.parseDouble(lines.get(1).split("\t")[1]),1e-12);
        assertEquals(-q(.8)*Math.sqrt(2),Double.parseDouble(lines.get(2).split("\t")[1]),1e-12);
    }

    @Test void adaptiveSizeTestsWeightedCoverage() throws Exception {
        input("expr","gene\ts\na\t1\nb\t2\nc\t3\n");
        var reg=input("reg","network\tregulator\ttarget\ttfmode\tlikelihood\nn\tA\ta\t1\t1\nn\tA\tb\t1\t1\nn\tB\ta\t1\t1\nn\tB\tb\t1\t0.5\n");
        assertEquals(0,run("viper","out","--regulon",reg.toString(),"--minsize","2","--adaptive-size","true"));
        var lines=Files.readAllLines(tmp.resolve("out/activity.tsv"));
        assertEquals(2,lines.size());assertTrue(lines.get(1).startsWith("A\t"));
        assertTrue(Files.readString(tmp.resolve("out/WARNINGS.md")).contains("regulons omitted"));
    }

    @Test void metaWeightsAlignRegulatorsAndPreserveZeroDenominator() {
        var first=Map.of("shared",new double[]{-2},"only",new double[]{3},"zero",new double[]{0});
        var second=Map.of("shared",new double[]{1},"zero",new double[]{0});
        var nets=List.of(new ViperActivityScores.Scores(Map.of(),first),new ViperActivityScores.Scores(Map.of(),second));
        var warnings=new ArrayList<String>();
        var scores=ViperActivityScores.integrate(nets,1,new double[]{1},warnings);
        assertEquals(-1,scores.get("shared")[0],1e-12);assertEquals(3,scores.get("only")[0],1e-12);
        assertTrue(Double.isNaN(scores.get("zero")[0]));assertFalse(warnings.isEmpty());
        scores=ViperActivityScores.integrate(nets,1,new double[]{0},warnings);assertEquals(1.5,scores.get("only")[0],1e-12);
        scores=ViperActivityScores.integrate(nets,1,new double[]{0,0},warnings);assertEquals(-.5,scores.get("shared")[0],1e-12);
    }

    @Test void sampleTransformationsRetainTiesAndDegenerateRows() {
        assertArrayEquals(new double[]{1.5,1.5,3,4},ViperActivitySignature.ranks(new double[]{0,0,2,Double.NaN},true),0);
        var values=new double[][]{{1,2,3},{0,0,0}};
        assertArrayEquals(new double[]{-1,0,1},ViperActivitySignature.transform(values,"scale")[0],1e-12);
        assertEquals(1/1.4826,ViperActivitySignature.transform(values,"mad")[0][2],1e-12);
        assertTrue(Double.isNaN(ViperActivitySignature.transform(values,"mad")[1][0]));
        assertEquals(-3,ViperActivitySignature.transform(values,"ttest")[0][0],1e-12);
    }

    @Test void twoGroupOrderDegeneracyAndSampleMapping() throws Exception {
        input("expr","gene\ta\tb\tc\td\ng\t3\t4\t1\t2\nconstant\t2\t2\t2\t2\nseparated\t3\t3\t2\t2\n");
        var groups=input("groups","sample\tgroup\nd\tB\nb\tA\na\tA\nc\tB\n");
        assertEquals(0,run("ttest","out","--groups",groups.toString(),"--group1","A","--group2","B"));
        var lines=Files.readAllLines(tmp.resolve("out/signature.tsv"));
        assertEquals("gene\tstatistic\tp_value",lines.get(0));
        assertEquals(Math.sqrt(8),Double.parseDouble(lines.get(1).split("\t")[1]),1e-12);
        assertEquals(1-Math.sqrt(.8),Double.parseDouble(lines.get(1).split("\t")[2]),1e-12);
        assertEquals("constant\tNaN\tNaN",lines.get(2));assertEquals("separated\tInf\t0.0",lines.get(3));
    }

    @Test void missingInputsSkipAndDuplicateEdgesFail() throws Exception {
        assertEquals(3,run("area","skip","--regulon","missing"));
        assertTrue(Files.readString(tmp.resolve("skip/WARNINGS.md")).contains("SKIP3"));
        input("expr","gene\ts\na\t1\nb\t2\n");
        var reg=input("reg","network\tregulator\ttarget\ttfmode\tlikelihood\nn\tA\ta\t1\t1\nn\tA\ta\t1\t1\n");
        assertEquals(2,run("area","fail","--regulon",reg.toString(),"--minsize","1"));
        assertFalse(Files.exists(tmp.resolve("fail/activity.tsv")));
    }
}
