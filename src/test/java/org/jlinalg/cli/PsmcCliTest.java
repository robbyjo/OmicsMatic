/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PsmcCliTest {
    @TempDir Path dir;

    private int run(String... args) {
        var cmd = new ArrayList<>(List.of("infer-original","--out",dir.resolve("out").toString()));
        cmd.addAll(Arrays.asList(args));
        try (var sink = new PrintStream(OutputStream.nullOutputStream())) {
            return PsmcCli.run(cmd.toArray(String[]::new),sink,sink);
        }
    }

    @Test void familyHelpListsEachOperationOnce() {
        var bytes = new java.io.ByteArrayOutputStream();
        try (var out = new PrintStream(bytes)) {
            assertEquals(0,PsmcCli.run(new String[]{"--help"},out,out));
        }
        String help = bytes.toString(java.nio.charset.StandardCharsets.UTF_8);
        for (String op : List.of("infer-original","trajectory","history","scrm-history")) {
            assertEquals(1,help.lines().filter(line -> line.startsWith("psmc "+op+" --input")).count());
        }
    }

    @Test void paperAndDefaultIntervalsAreDistinct() throws Exception {
        assertEquals(64,PsmcCli.intervals("4+25*2+4+6"));
        assertEquals(23,PsmcCli.intervals("4+5*3+4"));
        for (String bad : List.of("4++2","256*2","0","2**3","2+3x","1","99999999999"))
            assertThrows(IOException.class,()->PsmcCli.intervals(bad));
    }

    @Test void diploidObservationClassesAcrossContigs() throws Exception {
        Path input=dir.resolve("obs");
        Files.writeString(input,">one\nA0tK1m\n>two description\nCCRSWYNnb2\n");
        assertArrayEquals(new long[]{2,5,7,4},PsmcCli.observations(input));
        Files.writeString(input,">one\nNNN\n");
        assertThrows(IOException.class,()->PsmcCli.observations(input));
        Files.writeString(input,">one\nTTTK K\n");
        assertThrows(IOException.class,()->PsmcCli.observations(input));
    }

    @Test void unavailableInputAndRuntime() throws Exception {
        assertEquals(3,run("--input",dir.resolve("missing").toString()));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("PSMCFA"));
    }

    @Test void validInputMissingRuntime() throws Exception {
        Path input=dir.resolve("observed");
        Files.writeString(input,">chr22\nTKNTTTK\n");
        assertEquals(3,run("--input",input.toString(),"--exe",dir.resolve("absent.exe").toString()));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("0.6.5-r67"));
    }

    @Test void validatesEveryRoundAndRetainsOriginalInformationDiagnostic() throws Exception {
        Path fit=dir.resolve("result.psmc");
        String header="MM\tVersion: 0.6.5-r67\nMM\tn_seqs:1, sum_L:7, sum_n:2\n";
        String block="LK\t-0.5\nRI\tinf\nTR\t0.1\t0.02\nRS\t0\t0\t1\t3\t0.5\t0.4\nRS\t1\t5\t2\t1\t0.5\t0.6\nPA\t2 0.1 0.02 5 1\n//\n";
        String text=header+"RD\t0\n"+block+"RD\t1\n"+block;
        Files.writeString(fit,text);
        var m=new HashMap<String,Object>(); var w=new ArrayList<String>();
        Path out=dir.resolve("intervals.tsv");
        PsmcReport.check(fit,out,1,2,new long[]{1,5,2,0},m,w);
        assertEquals(4L,m.get("interval_rows"));
        assertEquals(2,m.get("nonfinite_relative_information_records"));
        assertEquals(5,Files.readAllLines(out).size());
        for (String broken: List.of(text.substring(0,text.length()-3),text.replace("RS\t1\t5","RS\t2\t5"),text.replace("\t5\t2\t1","\t5\tnan\t1"))) {
            Files.writeString(fit,broken);
            assertThrows(IOException.class,()->PsmcReport.check(fit,out,1,2,new long[]{1,5,2,0},m,w));
        }
    }
}
