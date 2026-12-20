/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SevenBridgesQcCliTest {
    @TempDir Path tmp;
    private static final String HEADER="sample\tfreemix\tdouble_error_fraction\tcoverage_15x\tproper_pairs\tmin_length\tnrd\n";
    private static final String GOOD="p1\t0.01\t1/501\t0.95\t0.951\t101\t0.019\n";
    private final ByteArrayOutputStream log=new ByteArrayOutputStream();
    private final PrintStream stream=new PrintStream(log);

    private Path run(String input,int code,String status) throws IOException {
        Path file=tmp.resolve("QC metrics.tsv"), result=tmp.resolve("result");
        if (input!=null) Files.writeString(file,input);
        String[] args={"seven-bridges-qc","--input",file.toString(),"--out",result.toString(),"--no-log","--no-config"};
        assertEquals(code,JLinAlgCli.run(args,stream,stream),log::toString);
        String state=Files.readString(result.resolve("analysis-status.json"));
        assertTrue(state.contains("\"status\":\""+status+"\""));
        assertTrue(state.contains("\"exit_code\":"+code));
        if (code!=0) {
            assertFalse(Files.exists(result.resolve("decisions.tsv")));
            assertFalse(Files.exists(result.resolve("summary.tsv")));
            String marker=code==3?"SKIP3":"FAIL2";
            assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains(marker));
            assertTrue(log.toString().contains(marker));
        }
        return result;
    }

    @Test void summaryAndActions() throws IOException {
        String rows=GOOD+"p2\t.005\t-\t.95\t.97\t110\t.02\n"
                +"p3\t.01\t-\t.93\t.97\t110\t-\n"
                +"p4\t.01\t1/501\t.94\t.97\t110\t-\n"
                +"p5\t.01\t1/500\t.94\t.97\t110\t-\n"
                +"p6\t0\t-\t1\t1\t101\t-\n";
        Path p=run(HEADER+rows,0,"completed");
        var d=Files.readAllLines(p.resolve("decisions.tsv"));
        assertEquals(7,d.size());
        assertEquals("p1\tPASS\tPASS\tPASS\tPASS\tPROCEED\tPASS",d.get(1));
        assertEquals("p3\tMISSING\tFAIL\tPASS\tPASS\tHOLD\tNOT_REACHED",d.get(3));
        assertEquals("p4\tPASS\tFAIL\tPASS\tPASS\tTOP_UP\tNOT_REACHED",d.get(4));
        assertEquals("6\t3\t1\t1\t1\t1\t1\t1",Files.readAllLines(p.resolve("summary.tsv")).get(1));
        for (var key:List.of("MISSING","TOP_UP","HOLD","Identity FAIL","Phase 2 FAIL","0.01","overview requires","phase 3 description says above"))
            assertTrue(log.toString().contains(key));
        assertTrue(Files.readString(p.resolve("manifest.yaml")).contains(FollowupSupport.hash(tmp.resolve("QC metrics.tsv"))));
    }
    @Test void duplicate() throws IOException {
        run(HEADER+GOOD+GOOD,2,"failed");
        assertTrue(log.toString().contains("Line 3"));
    }
    @Test void invalidLateField() throws IOException {
        run(HEADER+GOOD+"private_ID\t0\t-\t99\t1\t130\t-\n",2,"failed");
        assertFalse(log.toString().contains("private_ID"));
        assertTrue(log.toString().contains("Line 3"));
    }
    @Test void noRows() throws IOException {
        Path p=run(HEADER,0,"no_result");
        assertEquals(1,Files.readAllLines(p.resolve("decisions.tsv")).size());
        assertTrue(log.toString().contains("NO_RESULT"));
    }
    @Test void missing() throws IOException { run(null,3,"skipped"); }
    @Test void rejectSampleFormula() throws IOException { run(HEADER+"="+GOOD,2,"failed"); }
    @Test void noOverwrite() throws IOException {
        var p=run(HEADER+GOOD,0,"completed");
        String before=Files.readString(p.resolve("decisions.tsv"));
        assertEquals(2,SevenBridgesQcCli.run(new String[]{"--out",p.toString()},stream,stream));
        assertEquals(before,Files.readString(p.resolve("decisions.tsv")));
    }
    @Test void help() {
        assertEquals(0,SevenBridgesQcCli.run(new String[]{"--help"},stream,stream));
        for (var k:List.of("SKIP3","FAIL2","double_error_fraction","nrd","0.002","0.01"))
            assertTrue(log.toString().contains(k));
    }
}
