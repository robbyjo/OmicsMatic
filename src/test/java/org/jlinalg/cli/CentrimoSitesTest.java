/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class CentrimoSitesTest {
    @TempDir Path dir;
    private static final String HEADER="sequence_id\tstart\tstrand\tscore\n";
    @Test void eligibleSequencesHaveUnitMassAcrossTiedStrands() throws Exception {
        Path s=dir.resolve("sites.tsv");
        Files.writeString(s,HEADER+"a\t1\t+\t7\na\t1\t-\t7\na\t3\t+\t7\na\t2\t+\t2\nb\t4\t-\t5\nc\t4\t+\t4.9\n");
        var regular=CentrimoCounts.observations(s,5,5,false);
        assertEquals(2,regular.total());
        assertArrayEquals(new double[]{2./3,0,1./3,1,0},regular.bins(),1e-14);
        assertArrayEquals(new double[]{1./3,1,1./3,0,1./3},CentrimoCounts.observations(s,5,5,true).bins(),1e-14);
    }
    @Test void betaUsesFractionalSitesAndFisherUsesRoundedSites() throws Exception {
        assertEquals(Math.log(1-Math.pow(.8,3)),CentrimoWindows.logTail(1,3,.2),1e-14);
        assertEquals(Math.log(2/Math.PI*(Math.asin(Math.sqrt(.25))+Math.sqrt(.25*.75))),
                CentrimoWindows.logTail(.5,1,.25),1e-14);
        assertEquals(Math.log(1./6),CentrimoWindows.logFisher(1.5,2,.49,2),1e-14);
        assertEquals(0,CentrimoWindows.logFisher(.49,2,1.5,2));
    }
    @Test void regionsRespectParityTieOrderAndOriginalCorrection() throws Exception {
        var p=new CentrimoWindows.Counts(new double[]{0,0,8,0,0,0},8);
        var central=CentrimoWindows.test(p,0,0,false,1,10,new ArrayList<>());
        assertEquals(2,central.tests());assertEquals(2,central.regions().get(0).width());
        assertEquals(2,central.regions().get(0).first());
        var local=CentrimoWindows.test(p,0,0,true,1,10,new ArrayList<>());
        assertEquals(12,local.tests());assertEquals(1,local.regions().get(0).first());
        assertEquals(2,local.regions().get(0).width());
        assertEquals(Math.log(1-Math.pow(.98,3)),CentrimoWindows.adjust(Math.log(.02),3),1e-14);
        assertEquals(Math.log(1-Math.pow(.999999,1e6)),CentrimoWindows.adjust(Math.log(.01),100),5e-11);
    }
    @Test void tinyTailsRemainFiniteInLogSpace() throws Exception {
        double expected=2000*Math.log(.01);
        assertEquals(expected,CentrimoWindows.logTail(2000,2000,.01),1e-9);
        assertEquals(expected+Math.log(500),CentrimoWindows.adjust(expected,500),1e-9);
    }
    private int run(String dest,String... opts){
        var a=new ArrayList<>(List.of("enrich-sites","--out",dir.resolve(dest).toString(),"--sequence-length","7","--motif-width","3"));
        a.addAll(List.of(opts));return CentrimoSites.run(a.toArray(String[]::new),System.out,System.err);
    }
    @Test void commandChecksHistogramTotalsAndHandlesAbsentAndEmptyInput() throws Exception {
        Path f=dir.resolve("counts.tsv");
        Files.writeString(f,"position\tprimary\tcontrol\n-2\t0\t1\n-1\t0\t1\n0\t5\t1\n1\t0\t1\n2\t0\t1\n");
        assertEquals(0,run("ok","--counts",f.toString(),"--total-sites","5","--control-total-sites","5"));
        var fields=Files.readAllLines(dir.resolve("ok/best.tsv")).get(1).split("\t");
        assertEquals("0.0",fields[1]);assertEquals("1",fields[2]);assertEquals("5.0",fields[4]);assertEquals("1.0",fields[10]);
        assertEquals(2,run("bad","--counts",f.toString(),"--total-sites","3","--control-total-sites","5"));
        assertFalse(Files.exists(dir.resolve("bad/best.tsv")));
        assertEquals(3,run("absent","--sites",dir.resolve("missing").toString()));
        Path empty=dir.resolve("empty.tsv");Files.writeString(empty,HEADER);
        assertEquals(0,run("empty","--sites",empty.toString()));
        assertEquals(1,Files.readAllLines(dir.resolve("empty/best.tsv")).size());
        assertTrue(Files.exists(dir.resolve("empty/WARNINGS.md")));
    }
}
