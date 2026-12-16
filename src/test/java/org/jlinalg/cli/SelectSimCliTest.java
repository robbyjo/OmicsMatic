/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;

class SelectSimCliTest {
    @TempDir Path dir;
    private static final String H="Cohort\tPanel\tTumor_run\tSFE_1\tSFE_2\ttype\tnFDR2\n";
    private int run(String... args) {
        var msg=new ByteArrayOutputStream();
        try (var s=new PrintStream(msg)) { return SelectSimCli.run(args,s,s); }
    }
    private int nativeRun(String rows) throws Exception {
        Path f=Files.writeString(dir.resolve("pairs.tsv"),H+rows);
        return run("replicate","--input",f.toString(),"--out",dir.resolve("result").toString());
    }
    private String table() throws Exception {
        return Files.readString(dir.resolve("result/replication.tsv"));
    }

    @Test void distinctCohortsAndReverseOrder() throws Exception {
        assertEquals(0,nativeRun("TCGA\tall\tPan-can\tA\tB\tME\t0\nMSK Primary\tA1\tPan-can\tB\tA\tME\t0.02\n"
            +"MSK Primary\tA2\tPan-can\tB\tA\tME\t0.01\nDFCI Primary\tall\tPan-can\tB\tA\tCO\t.03\n"));
        assertTrue(table().contains("A\tB\tME\tTCGA|MSK Primary\t2\ttrue"));
        assertTrue(table().contains("A\tB\tCO\tDFCI Primary\t1\tfalse"));
    }
    @Test void combinedPanelOverrides() throws Exception {
        assertEquals(0,nativeRun("TCGA\tall\tPan-can\tA\tB\tME\t0\nMSK Primary\tX\tPan-can\tA\tB\tME\t.03\n"
                +"MSK Primary\tall\tPan-can\tB\tA\tCO\t.55\n"));
        assertTrue(table().contains("ME\tTCGA\t1\tfalse\tTCGA|MSK Primary\t2\ttrue\ttrue"));
    }
    @Test void exactBoundary() throws Exception {
        assertEquals(0,nativeRun("TCGA\tall\tPan-can\tA\tB\tME\t.25\nMSK Primary\tall\tPan-can\tB\tA\tME\t.19\n"));
        assertTrue(table().contains("\t1\tfalse\tTCGA|MSK Primary\t2\ttrue\ttrue"));
    }
    @Test void tumorClassesMustBeShared() throws Exception {
        assertEquals(0,nativeRun("TCGA\tall\tX\tA\tB\tME\t.01\nMSK Primary\tall\tX\tB\tA\tME\t.03\n"));
        assertTrue(table().contains("\t2\tfalse\tTCGA|MSK Primary\t2\tfalse"));
    }
    @Test void rejectDuplicatedComparison() throws Exception {
        assertEquals(2,nativeRun("TCGA\tall\tX\tA\tB\tME\t.01\nTCGA\tall\tX\tB\tA\tME\t.03\n"));
        assertFalse(Files.exists(dir.resolve("result/replication.tsv")));
    }
    @Test void invalidFdrFails() throws Exception {
        assertEquals(2,nativeRun("TCGA\tall\tPan-can\tA\tB\tCO\tNaN\nMSK Primary\tall\tPan-can\tB\tA\tCO\t.1\n"));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("FAIL2"));
    }
    @Test void skipMissingInterpreter() throws Exception {
        assertEquals(3,run("fit","--cohort","TCGA","--matrix-dir",dir.toString(),"--out",dir.resolve("fit").toString()));
        assertTrue(Files.readString(dir.resolve("fit/WARNINGS.md")).contains("SKIP3"));
    }
    @Test void rejectUnverifiedRelease() {
        assertEquals(2,run("fit","--cohort","TCGA","--matrix-dir",dir.toString(),"--provider-version","9.0",
                "--out",dir.resolve("fit").toString()));
    }
    @Test void rejectMatchedSeparatePanels() {
        assertEquals(2,run("fit","--cohort","MSK","--matrix-dir",dir.toString(),"--scope","matched",
                "--panels","both","--out",dir.resolve("fit").toString()));
    }
}
