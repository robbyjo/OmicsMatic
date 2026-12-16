/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GeNormAnalysisTest {
    @TempDir Path tmp;
    static final String HEAD = "sample_id\tA\tB\tT\n";
    private Path write(String name,String text) throws Exception {
        return Files.writeString(tmp.resolve(name),text);
    }
    private int run(String op,String dest,String scale,Path file,String... extra) {
        var args = new ArrayList<>(List.of(op,"--input",file.toString(),"--out",tmp.resolve(dest).toString(),"--scale",scale));
        args.addAll(List.of(extra));
        return GeNormAnalysis.run(args.toArray(String[]::new),System.out,System.err);
    }
    private String[] row(String relative,int index) throws Exception {
        return Files.readAllLines(tmp.resolve(relative)).get(index).split("\t",-1);
    }

    @Test void ranksWithStableInputOrderForExactTiesAndNoVariationForFinalPair() throws Exception {
        var f=write("m",HEAD+"x\t2\t4\t8\ny\t4\t8\t16\nz\t8\t16\t32\n");
        assertEquals(0,run("rank","rank","quantity",f));
        assertArrayEquals(new String[]{"B","1","true"},row("rank/ranking.tsv",1));
        assertArrayEquals(new String[]{"T","1","true"},row("rank/ranking.tsv",2));
        assertArrayEquals(new String[]{"A","3","false"},row("rank/ranking.tsv",3));
        assertEquals(2,Files.readAllLines(tmp.resolve("rank/variation.tsv")).size());
        assertEquals("0.0",row("rank/variation.tsv",1)[2]);
        var refs=write("refs","A\nB\n");
        assertEquals(0,run("rank","pair","quantity",f,"--references",refs.toString()));
        assertEquals(1,Files.readAllLines(tmp.resolve("pair/variation.tsv")).size());
        assertEquals(3,Files.readAllLines(tmp.resolve("pair/stability.tsv")).size());
    }

    @Test void fixedReferencesAndTwoControlMeansProduceDistinctFolds() throws Exception {
        var f=write("m",HEAD+"x\t1\t1\t2\ny\t1\t1\t8\nz\t2\t8\t32\n");
        var refs=write("ref","B\nA\n");var ids=write("ids","x\ny\n");
        for (String method:List.of("arithmetic","geometric")) {
            assertEquals(0,run("normalize",method,"quantity",f,"--references",refs.toString(),
                    "--calibrators",ids.toString(),"--control-mean",method));
            assertEquals(4,Double.parseDouble(row(method+"/factors.tsv",3)[2]),1e-13);
            assertEquals(8,Double.parseDouble(row(method+"/normalized.tsv",3)[3]),1e-13);
            assertEquals(method.equals("geometric") ? 2 : 1.6,Double.parseDouble(row(method+"/normalized.tsv",3)[5]),1e-13);
        }
        assertEquals(0,run("normalize","unscaled","quantity",f,"--references",refs.toString()));
        assertEquals("NA",row("unscaled/normalized.tsv",3)[5]);
    }

    @Test void cqUsesNamedAssayEfficienciesAndMeanOfNamedCalibratorCycles() throws Exception {
        var f=write("cq",HEAD+"x\t20\t24\t26\ny\t22\t22\t24\nz\t21\t21\t20\n");
        var refs=write("ref","A\nB\n");var ids=write("ids","y\nx\n");var e=write("eff","gene\tefficiency\nT\t1.8\nB\t1.5\nA\t2.0\n");
        assertEquals(0,run("normalize","n","cq",f,"--references",refs.toString(),"--calibrators",ids.toString(),"--efficiencies",e.toString()));
        assertEquals(1.5,Double.parseDouble(row("n/factors.tsv",3)[2]),1e-12);
        assertEquals(Math.pow(1.8,5)/1.5,Double.parseDouble(row("n/normalized.tsv",3)[5]),1e-12);
        assertEquals(0,run("rank","r","cq",f,"--calibrators",ids.toString(),"--efficiencies",e.toString()));
        assertEquals(6,Files.readAllLines(tmp.resolve("r/stability.tsv")).size());
    }

    @Test void zeroNegativeMissingOrAmbiguousDataAndUnknownGroupsFailCleanly() throws Exception {
        var refs=write("refs","A\nB\n");
        for (String bad:List.of("0","-2","NA","1f","NaN","1e400")) {
            var f=write("m",HEAD+"x\t"+bad+"\t2\t3\ny\t1\t4\t2\n");
            assertEquals(2,run("normalize","bad"+bad,"quantity",f,"--references",refs.toString()));
            assertFalse(Files.exists(tmp.resolve("bad"+bad+"/factors.tsv")));
        }
        var f=write("m",HEAD+"x\t21\t23\t25\ny\t22\t24\t24\n");
        assertEquals(2,run("rank","need-control","cq",f));
        var ids=write("ids","x\n");
        assertEquals(3,run("rank","absent-eff","cq",f,"--calibrators",ids.toString(),"--efficiencies",tmp.resolve("missing-file").toString()));
        var badE=write("eff","gene\tefficiency\nA\t2\nB\t2\nB\t1.5\n");
        assertEquals(2,run("rank","bad-eff","cq",f,"--calibrators",ids.toString(),"--efficiencies",badE.toString()));
        assertEquals(2,run("normalize","unknown-sample","quantity",f,"--references",refs.toString(),"--calibrators",write("u","absent\n").toString()));
    }

    @Test void preservesFiniteLogEffectsWhenLinearRepresentationOverflowsOrUnderflows() throws Exception {
        var f=write("m",HEAD+"a\t0\t0\t1000\nb\t0\t0\t1001\nc\t0\t0\t-1000\n");
        var refs=write("refs","A\nB\n");var ids=write("ids","a\nb\n");
        assertEquals(0,run("normalize","n","log2-quantity",f,"--references",refs.toString(),
                "--calibrators",ids.toString(),"--control-mean","arithmetic"));
        var result=row("n/normalized.tsv",3);
        assertEquals(-2000-Math.log(1.5)/Math.log(2), Double.parseDouble(result[4]),1e-10);
        assertEquals("NA",result[5]);
        assertTrue(Files.readString(tmp.resolve("n/WARNINGS.md")).contains("linear"));
    }
}
