/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Macs3HmmratacTest {
    @TempDir Path tmp;
    private int run(String... args) {
        try (PrintStream quiet=new PrintStream(OutputStream.nullOutputStream())) {
            return Macs3Hmmratac.run(args,quiet,quiet);
        }
    }
    private Path bed() throws IOException {return Files.writeString(tmp.resolve("fragments with spaces.bed"),"chr1\t3\t120\n");}

    /** These process fixtures exercise exit protocol. Scientific checks use MACS3 itself. */
    private Path executable(String version, String posix, String windows) throws IOException {
        boolean win=System.getProperty("os.name").toLowerCase(Locale.ROOT).contains("win");
        Path file=tmp.resolve(win?"test-macs3.cmd":"test-macs3");
        String shell="#!/bin/sh\nif [ \"$1\" = --version ]; then echo 'macs3 "+version+"'; exit 0; fi\n"+posix+"\n";
        String batch="@echo off\r\nif \"%~1\"==\"--version\" (\r\necho macs3 "+version+"\r\nexit /b 0\r\n)\r\n"+windows+"\r\n";
        Files.writeString(file,win?batch:shell);
        if (!win) assertTrue(file.toFile().setExecutable(true));
        return file;
    }
    @Test void helpExplainsInputsAndStatus() {
        assertEquals(0,run("--help"));
        for (String label:List.of("3.0.3","three tab-separated","--modelonly","--cutoff-analysis-only","WARNINGS.md"))
            assertTrue(Macs3Hmmratac.HELP.contains(label));
    }
    @Test void unavailableRuntimeProvidesRecovery() throws Exception {
        Path out=tmp.resolve("skip");
        assertEquals(3,run("--input",bed().toString(),"--format","BEDPE","--macs3",tmp.resolve("absent").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("MACS3==3.0.3"));
        assertFalse(Files.exists(out.resolve("NA_accessible_regions.narrowPeak")));
    }
    @Test void rejectsAnotherReleaseBeforeRunningIt() throws Exception {
        Path out=tmp.resolve("wrong");
        assertEquals(3,run("--input",bed().toString(),"--macs3",executable("3.1.0","exit 99","exit /b 99").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("3.1.0"));
    }
    @Test void cutoffEarlyStopValidatesTableAndRecordsExitOne() throws Exception {
        Path out=tmp.resolve("cutoff");
        String header="score\tnpeaks\tlpeaks\tavelpeak", row="2.34\t11\t440\t40.00";
        String posix="printf '%s\\n' '"+header+"' '"+row+"' > NA_cutoff_analysis.tsv\nexit 1";
        String windows=">NA_cutoff_analysis.tsv echo "+header+"\r\n>>NA_cutoff_analysis.tsv echo "+row+"\r\nexit /b 1";
        Path input=bed();
        assertEquals(0,run("--input",input.toString(),"--input",input.toString(),"--format","BEDPE","--cutoff-analysis-only",
                "--means","50","200","400","600","--macs3",executable("3.0.3",posix,windows).toString(),"--out",out.toString()));
        String manifest=Files.readString(out.resolve("manifest.yaml"));
        assertTrue(manifest.contains("upstream_exit_code: 1")); assertTrue(manifest.contains("cutoff_rows: 1"));
        assertFalse(Files.exists(out.resolve("NA_model.json")));
        assertEquals(1,Macs3Hmmratac.cutoffRows(out.resolve("NA_cutoff_analysis.tsv")));
    }
    @Test void exceptionWithCutoffFileRemainsFailure() throws Exception {
        Path out=tmp.resolve("trace");
        String header="score\tnpeaks\tlpeaks\tavelpeak";
        String posix="printf '%s\\n' '"+header+"' > NA_cutoff_analysis.tsv\necho 'Traceback (most recent call last):'\nexit 1";
        String windows=">NA_cutoff_analysis.tsv echo "+header+"\r\necho Traceback (most recent call last):\r\nexit /b 1";
        assertEquals(2,run("--input",bed().toString(),"--format","BEDPE","--cutoff-analysis-only","--macs3",
                executable("3.0.3",posix,windows).toString(),"--out",out.toString()));
        assertTrue(Files.isRegularFile(out.resolve("upstream.log")));
        assertFalse(Files.exists(out.resolve("NA_cutoff_analysis.tsv")));
    }
    @Test void failedFullTrainingRetainsOnlyTheCompletedCutoffDiagnostic() throws Exception {
        String header="score\tnpeaks\tlpeaks\tavelpeak", row="2.34\t11\t440\t40.00";
        String posix="printf '%s\\n' '"+header+"' '"+row+"' > NA_cutoff_analysis.tsv\necho 'Not enough training regions'\nexit 1";
        String windows=">NA_cutoff_analysis.tsv echo "+header+"\r\n>>NA_cutoff_analysis.tsv echo "+row+"\r\necho Not enough training regions\r\nexit /b 1";
        Path out=tmp.resolve("failed-training");
        assertEquals(2,run("--input",bed().toString(),"--format","BEDPE","--macs3",executable("3.0.3",posix,windows).toString(),"--out",out.toString()));
        assertEquals(1,Macs3Hmmratac.cutoffRows(out.resolve("diagnostics/NA_cutoff_analysis.tsv")));
        assertFalse(Files.exists(out.resolve("NA_model.json")));assertFalse(Files.exists(out.resolve("NA_cutoff_analysis.tsv")));
    }
    @Test void rejectsUnimplementedFormatsAndInvalidNumericOptions() throws Exception {
        Path input=bed(), out=tmp.resolve("frag");
        assertEquals(2,run("--format","FRAG","--input",input.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("multiplicity"));
        assertEquals(2,run("--prescan-cutoff","NaN","--input",input.toString(),"--out",tmp.resolve("nan").toString()));
        assertEquals(2,run("--training",input.toString(),"--model",input.toString(),"--input",input.toString(),"--out",tmp.resolve("modes").toString()));
    }
    @Test void rejectsBedtoolsPairsInsteadOfDroppingMateColumns() throws Exception {
        Path p=Files.writeString(tmp.resolve("six.bedpe"),"chr1\t0\t20\tchr1\t100\t120\n");
        Path out=tmp.resolve("invalid-bedpe");
        assertEquals(2,run("--input",p.toString(),"--format","BEDPE","--macs3",executable("3.0.3","exit 20","exit /b 20").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("three tab-separated"));
    }
    @Test void missingProductsFailAndExistingOutputIsPreserved() throws Exception {
        Path out=tmp.resolve("incomplete"), input=bed();
        assertEquals(2,run("--input",input.toString(),"--format","BEDPE","--modelonly","--macs3",executable("3.0.3","exit 0","exit /b 0").toString(),"--out",out.toString()));
        String saved=Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(saved.contains("Missing expected MACS3 output"));
        assertEquals(2,run("--input",input.toString(),"--out",out.toString()));
        assertEquals(saved,Files.readString(out.resolve("WARNINGS.md")));
    }
}
