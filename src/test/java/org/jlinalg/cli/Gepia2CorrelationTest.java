/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Gepia2CorrelationTest {
    @TempDir Path tmp;
    private Path write(String name,String text) throws Exception {
        Path f=tmp.resolve(name);Files.writeString(f,text);return f;
    }
    private int run(String out,String... extra) {
        var a=new ArrayList<>(List.of("correlate","--expression",tmp.resolve("x").toString(),"--pairs",tmp.resolve("p").toString(),
                                      "--out",tmp.resolve(out).toString()));
        a.addAll(Arrays.asList(extra));
        try (var log=new PrintStream(new ByteArrayOutputStream())) {
            return Gepia2Correlation.run(a.toArray(String[]::new),log,log);
        }
    }
    private List<String[]> rows(String out,String file) throws Exception {
        return Files.readAllLines(tmp.resolve(out).resolve(file)).stream().skip(1).map(s->s.split("\t",-1)).toList();
    }

    @Test void analyticPearsonAndUndefinedPairs() {
        var f=Gepia2Pearson.test(new double[]{0,1,2},new double[]{0,2,1});
        assertEquals(.5,f.r(),1e-15);assertEquals(2./3,f.p(),1e-13);
        assertEquals("insufficient-pairs",Gepia2Pearson.test(new double[]{2,4},new double[]{4,8}).status());
        assertEquals("constant-y",Gepia2Pearson.test(new double[]{1,1,2},new double[]{7,7,7}).status());
        var anti=Gepia2Pearson.test(new double[]{1,2,3,4},new double[]{5,3,1,-1});
        assertEquals(-1,anti.r());assertEquals(0,anti.p());assertEquals(Double.NEGATIVE_INFINITY,anti.log10P());
    }

    @Test void nearPerfectIncludesFiniteTailAndOrdinaryUnderflow() {
        var fit=Gepia2Pearson.test(new double[]{0,1,2,3,4,5},new double[]{0,2,4,6,8,10+1e-12});
        assertEquals(1,fit.r(),1e-15);assertTrue(fit.p()>0 && fit.p()<1e-49);assertTrue(Double.isFinite(fit.log10P()));
        double[] x=new double[1600],y=new double[1600];
        for (int i=0;i<x.length;i++) {x[i]=i;y[i]=i+10*Math.sin(i);}
        fit=Gepia2Pearson.test(x,y);
        assertEquals(0,fit.p());assertTrue(Double.isFinite(fit.log10P()) && fit.log10P() < -1000);
    }

    @Test void missingMembersAndExplicitSpecimenPopulation() throws Exception {
        write("x","feature\ts0\ts1\ts2\ts3\nA\t0\t1\t2\tNA\nB\t0\t2\t1\t5\n");
        write("p","x\ty\nA\tB\nUNKNOWN\tB\n");
        Path roster=write("roster","sample\tcohort\ns3\tSkin\ns0\tSkin\ns1\tSkin\ns2\tSkin\nunknown\tSkin\n");
        assertEquals(0,run("r","--cohorts",roster.toString(),"--plots","true"));
        var results=rows("r","correlations.tsv");
        assertEquals(List.of("Skin","A","B","3"),List.of(Arrays.copyOf(results.get(0),4)));
        assertEquals(List.of("ok","5","4","1","supplied","supplied","scatter-0001.png"),List.of(Arrays.copyOfRange(results.get(0),7,14)));
        assertEquals("feature-absent",results.get(1)[7]);
        assertEquals(3,rows("r","points.tsv").size());assertEquals("unknown",rows("r","unmatched.tsv").get(0)[1]);
        assertEquals(800,ImageIO.read(tmp.resolve("r/scatter-0001.png").toFile()).getWidth());
    }

    @Test void signatureUsesMeanOfLogForEveryConstituent() throws Exception {
        write("x","id\ta\tb\tc\td\nA\t0\t3\t7\tNA\nB\t3\t3\t7\t7\nC\t1\t4\t2\t5\n");
        write("p","x\ty\nsig\tC\n");
        Path si=write("s","signature\tfeature\nsig\tA\nsig\tB\n");
        assertEquals(0,run("r","--input-scale","tpm","--signatures",si.toString()));
        var pt=rows("r","points.tsv");
        assertEquals(3,pt.size());
        assertEquals(1,Double.parseDouble(pt.get(0)[4]),1e-14);
        assertEquals(4,Double.parseDouble(pt.get(1)[5]));
        assertEquals(Math.log(5)/Math.log(2),Double.parseDouble(pt.get(1)[7]),1e-14);
        assertEquals("mean log2(TPM+1)",rows("r","correlations.tsv").get(0)[11]);
        assertEquals(2,run("bad","--signatures",si.toString()));
    }

    @Test void geneDisplayDiffersFromLinearTestAndRejectsInvalidScales() throws Exception {
        write("x","id\ta\tb\tc\nA\t0\t2\t3\nB\t1\t0\t2\n");write("p","x\ty\nA\tB\n");
        assertEquals(0,run("linear","--input-scale","log2-tpm-plus-one"));
        assertEquals(3,Double.parseDouble(rows("linear","points.tsv").get(1)[4]),1e-14);
        assertEquals(2,Double.parseDouble(rows("linear","points.tsv").get(1)[6]));
        assertEquals(0,run("logged","--input-scale","log2-tpm-plus-one","--gene-scale","log2p1"));
        assertEquals(2,Double.parseDouble(rows("logged","points.tsv").get(1)[4]));
        write("x","id\ta\tb\tc\nA\t-1\t2\t3\nB\t1\t0\t2\n");
        assertEquals(2,run("bad","--input-scale","tpm"));
        assertEquals(2,run("untyped","--gene-scale","log2p1"));
    }

    @Test void duplicateInputsFailCleanly() throws Exception {
        write("x","id\ta\ta\tb\nA\t1\t2\t3\nB\t3\t4\t5\n");write("p","x\ty\nA\tB\n");
        assertEquals(2,run("dup"));
        write("x","id\ta\tb\tc\nA\t1\t2\t3\nB\t3\t4\t5\n");
        write("p","x\ty\nA\tB\nA\tB\n");assertEquals(2,run("pairs"));
    }
}
