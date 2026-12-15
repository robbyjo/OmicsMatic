/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class RSurvivalNativeTest {
    @TempDir Path root;
    private int run(String text,String operation,String... options) throws Exception {
        Path table=root.resolve("source.tsv");
        Files.writeString(table,text);
        var args=new ArrayList<>(List.of(operation,"--input",table.toString(),"--time","time","--event","event","--out",root.resolve("results").toString()));
        args.addAll(List.of(options));
        return RSurvivalNative.run(args.toArray(String[]::new),System.out,System.err);
    }
    private List<String[]> rows(String file) throws Exception {
        return Files.readAllLines(root.resolve("results").resolve(file)).stream().skip(1).map(s->s.split("\t",-1)).toList();
    }
    @Test void tiedEventsCensoringLandmarksAndGreenwood() throws Exception {
        assertEquals(0,run("time\tevent\n1\t0\n1\t1\n2\t0\n3\t1\nNA\t1\n","km","--times","0,1,1.5,2.5,3,5"));
        var curve=rows("curve.tsv");
        assertArrayEquals(new String[]{"4","1","1","0.75"},Arrays.copyOfRange(curve.get(0),2,6));
        assertEquals(.21650635094610965,Double.parseDouble(curve.get(0)[6]),1e-14);
        assertEquals(.4259323,Double.parseDouble(curve.get(0)[7]),1e-7);
        assertEquals("NA",curve.get(2)[6]);
        var risk=rows("risk.tsv");
        assertEquals(5,risk.size());
        assertArrayEquals(new String[]{"1","0","1"},Arrays.copyOfRange(risk.get(3),2,5));
        assertEquals("0",risk.get(2)[3]);
        assertEquals("3.0",rows("medians.tsv").get(0)[3]);
        assertEquals("NA",rows("medians.tsv").get(0)[5]);
    }
    @Test void halfProbabilityPlateauUsesNextDropForMedian() throws Exception {
        assertEquals(0,run("time\tevent\n1\t1\n1\t1\n2\t0\n3\t1\n","km","--conf-type","log-log"));
        assertEquals("2.0",rows("medians.tsv").get(0)[3]);
        assertTrue(Double.parseDouble(rows("curve.tsv").get(0)[7])<0.1);
    }
    @Test void nearTiesUseToleranceOnActualTimeScale() throws Exception {
        assertEquals(0,run("time\tevent\n1000\t1\n1000.000001\t0\n2000\t0\n","km"));
        assertEquals(2,rows("curve.tsv").size());
        assertEquals("1",rows("curve.tsv").get(0)[4]);
    }
    @Test void threeGroupsStratifiedWeightedStockSurvdiff() throws Exception {
        int[] t={1,2,2,4,1,2,3,4,1,2,3,5},d={1,0,1,1,0,1,1,0,1,0,1,0};
        var cases=new ArrayList<RSurvivalNative.Subject>();
        for (int i=0;i<t.length;i++) cases.add(new RSurvivalNative.Subject(t[i],d[i]==1,"ABC".substring(i%3,i%3+1),i<6?"a":"b"));
        var a=RSurvivalNative.logrank(cases,0);
        assertEquals(2,a.df()); assertEquals(1.38080495356037147,a.chisq(),1e-13);
        var b=RSurvivalNative.logrank(cases,1);
        assertEquals(.4892235914701738,b.p(),1e-13);
        assertArrayEquals(new double[]{2.25,5./6,8./3},b.observed(),1e-14);
    }
    @Test void noOverlapInRiskSetsReturnsStockZeroDf() throws Exception {
        assertEquals(0,run("time\tevent\tgrp\n1\t0\ta\n1\t0\ta\n2\t0\tb\n2\t1\tb\n","logrank","--group","grp"));
        assertArrayEquals(new String[]{"0.0","0","1.0"},rows("test.tsv").get(0));
    }
    @Test void refusesAmbiguousEventCodingAndIncompleteModel() throws Exception {
        assertEquals(2,run("time\tevent\n1\t2\n","km"));
        assertFalse(Files.exists(root.resolve("results/curve.tsv")));
    }
    @Test void separationDoesNotReturnFiniteCoxCoefficients() throws Exception {
        assertEquals(2,run("time\tevent\tx\n1\t1\t1\n2\t1\t1\n3\t0\t0\n4\t0\t0\n","cox","--covariates","x"));
        assertFalse(Files.exists(root.resolve("results/coefficients.tsv")));
    }
    private void zeroTimeCox(String method,double beta,double se,double ll) throws Exception {
        String text="time\tevent\tx\n0\t1\t0\n0\t1\t1\n0\t0\t2\n2\t1\t2\n2\t0\t0\n"
                   +"3\t1\t1\n5\t1\t0\n5\t0\t2\n7\t0\t1\n9\t1\t0\n";
        assertEquals(0,run(text,"cox","--covariates","x","--ties",method));
        var co=rows("coefficients.tsv").get(0);
        assertEquals(beta,Double.parseDouble(co[1]),1e-8);
        assertEquals(se,Double.parseDouble(co[3]),1e-8);
        assertEquals(ll,Double.parseDouble(rows("model.tsv").get(0)[3]),1e-8);
    }
    @Test void efronKeepsTiedDeathsAndCensorAtZero() throws Exception {
        zeroTimeCox("efron",-.075806661423731617,.551815472518101369,-9.431947928756944322);
    }
    @Test void breslowKeepsTiedDeathsAndCensorAtZero() throws Exception {
        zeroTimeCox("breslow",-.062881033206144923,.553424327950911898,-9.540318511112342748);
    }
    @Test void readsQuotedTsvAndPreservesLiteralEmbeddedQuotes() throws Exception {
        Path input=root.resolve("quoted.tsv");
        Files.writeString(input,"\"time\"\t\"event\"\t\"class\"\n\"1\"\t\"0\"\t\"BK\"\n"
                              +"2\t1\t\"A \"\"quoted\"\"\tgroup\"\n3\t1\t\" space \"\n");
        var opts=Map.of("input",input.toString(),"time","time","event","event","group","class");
        var cases=RSurvivalNative.readSubjects(opts,new ArrayList<>());
        assertEquals(List.of("BK","A \"quoted\"\tgroup"," space "),cases.stream().map(RSurvivalNative.Subject::group).toList());
    }
}
