/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class GleanrCovarianceTest {
    @TempDir Path dir;
    private static final String HEADER="trait1\ttrait2\tstatus\tgcov_intercept\tgcov_intercept_se\n";
    private static final String PANEL="trait\tsample_sd\nB\t1\nA\t1\n";
    private static final String AB="A\tB\tOK\t0.4\t0.2\n";
    private static final String MORE="C\tB\tOK\t0\t0.02\nA\tC\tOK\t0\t0.02\n";
    private String log;

    private int run(String key,String panel,String data,String... extra) throws Exception {
        var cmd=new ArrayList<>(List.of("gleanr-covariance","--traits",dir.resolve(key+".traits").toString(),
                "--diagnostics",dir.resolve(key+".fits").toString(),"--out",dir.resolve(key).toString()));
        if (panel!=null) Files.writeString(dir.resolve(key+".traits"),panel);
        Files.writeString(dir.resolve(key+".fits"),HEADER+data);
        Collections.addAll(cmd,extra);
        var bytes=new ByteArrayOutputStream();
        var text=new PrintStream(bytes);
        int result=LdscToolsCli.run(cmd.toArray(String[]::new),text,text);
        log=bytes.toString();
        return result;
    }

    private String get(String name,String column) throws Exception {
        try (var t=PhmTables.open(dir.resolve(name+".tsv"),column)) {
            return t.getRecords().get(0).get(column);
        }
    }

    @Test void fullScreenChangesAdmissionBeforeSubsetting() throws Exception {
        var screen=Files.writeString(dir.resolve("all"),"trait\nA\nB\nC\n");
        assertEquals(0,run("all3",PANEL,AB+MORE,"--screen",screen.toString()),log);
        assertEquals("BH",get("all3/screening","filter"));
        assertEquals(.1365007916890753,Double.parseDouble(get("all3/screening","bh_q")),1e-13);
        assertEquals("NA",get("all3/summary","gamma"));
        assertEquals(0,run("two",PANEL,AB),log);
        assertEquals("PASS",get("two/screening","filter"));
        assertEquals("B",get("two/adjusted","trait"));
        assertEquals(.3,Double.parseDouble(get("two/adjusted","A")),1e-14);
        assertTrue(log.contains("--screen"));
    }

    @Test void thresholdAndUndefinedStatistics() throws Exception {
        assertEquals(0,run("near",PANEL,AB.replace("0.4","0.391998")),log);
        assertEquals("INTERVAL",get("near/screening","filter"));
        assertEquals(0,run("zero",PANEL,"A\tB\tOK\t0\t0\n"),log);
        assertEquals("NA",get("zero/screening","two_sided_p"));
        assertEquals("0",get("zero/summary","bh_tests"));
        assertTrue(log.contains("0/0"));
    }

    @Test void reciprocalRequiresExplicitPermissionAndPreservesBothDirections() throws Exception {
        String reverse="B\tA\tOK\t0.4\t0.2\n";
        assertEquals(2,run("duplicate",PANEL,AB+reverse));
        assertEquals(2,run("same",PANEL,AB+AB,"--reciprocal","true"));
        assertEquals(0,run("mismatch",PANEL,AB+reverse.replace("0.4","0.5"),"--reciprocal","true"),log);
        assertEquals("1",get("mismatch/summary","asymmetric_pairs"));
        assertTrue(log.contains("DIRECTIONAL DIFFERENCES"));
        assertEquals("0.5",get("mismatch/scaled","A"));
        double gamma=.08/.41;
        assertEquals(gamma,Double.parseDouble(get("mismatch/summary","gamma")),1e-14);
        assertEquals(.5*(1-gamma),Double.parseDouble(get("mismatch/whitening-input","A")),1e-14);
        assertEquals(0,run("both",PANEL,AB+reverse,"--reciprocal","true"),log);
        assertEquals("2",get("both/summary","bh_tests"));
        assertEquals("1",get("both/summary","screen_pairs"));
    }

    @Test void invalidPairsAndSdDoNotPublishMatrices() throws Exception {
        int i=0;
        for (String data:List.of("",AB.replace("OK","FAIL2"), AB.replace("A","C"), AB.replace("A","B"),
                AB.replace("0.4","NaN"),AB.replace("0.2","-1"),AB+AB)) {
            String name="bad"+i++;
            assertEquals(2,run(name,PANEL,data),log);
            assertFalse(Files.exists(dir.resolve(name+"/screening.tsv")));
            assertTrue(log.contains("FAIL2"));
        }
        assertEquals(2,run("dup",PANEL.replace("A","B"),AB));
        assertEquals(2,run("invalid",PANEL.replace("1","0"),AB));
        assertEquals(2,run("badGamma",PANEL,AB.replace("0.2","0.5"),"--filter","prepared"));
        assertFalse(Files.exists(dir.resolve("badGamma/adjusted.tsv")));
        assertTrue(Files.readString(dir.resolve("badGamma/WARNINGS.md")).contains("gamma"));
    }

    @Test void absentRosterIsActionableSkip() throws Exception {
        assertEquals(3,run("absent",null,AB),log);
        assertTrue(log.contains("SKIP3"));
        assertTrue(Files.readString(dir.resolve("absent/analysis-status.json")).contains("skipped"));
        assertFalse(Files.exists(dir.resolve("absent/whitener.tsv")));
    }
}
