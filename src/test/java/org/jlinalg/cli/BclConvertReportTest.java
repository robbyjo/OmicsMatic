/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BclConvertReportTest {
    @TempDir Path dir;
    static final String HEADER="Lane,SampleID,Index,# Reads,# Perfect Index Reads,# One Mismatch Index Reads";
    int run(String content,String dest) throws Exception {
        Path f=Files.writeString(dir.resolve("input.csv"),content);
        return BclConvertReport.run(new String[]{"--input",f.toString(),"--out",dir.resolve(dest).toString()},System.out,System.err);
    }
    @Test void preservesRawRowsAndAggregatesWideCounts() throws Exception {
        String f="\ufeff"+HEADER+",# of >= Q30 Bases (PF),Mean Quality Score (PF)\r\n"
                +"1,\"sample, A\",AC-TG,4000000000,3999999990,10,54000000000,32.5\r\n"
                +"1,Undetermined,Undetermined,1000000000,1000000000,0,10000000000,31.2\r\n";
        assertEquals(0,run(f,"ok"));
        var summary=Files.readAllLines(dir.resolve("ok/summary.tsv"));
        assertEquals("run\tall\t2\t5000000000\t4000000000\t1000000000\t0.8\t3999999990\t10\tNA\t64000000000",summary.get(1));
        assertTrue(Files.readString(dir.resolve("ok/rows.tsv")).contains("1000000000\t1000000000\t0"));
    }
    @Test void unindexedAndZeroYieldAndUnknownCounts() throws Exception {
        assertEquals(0,run(HEADER+",# Two Mismatch Index Reads\n1,s,,0,,0,0\n","empty"));
        assertTrue(Files.readString(dir.resolve("empty/summary.tsv")).contains("run\tall\t1\t0\t0\t0\tNA\tNA\t0\t0\tNA"));
        assertTrue(Files.readString(dir.resolve("empty/WARNINGS.md")).contains("zero"));
    }
    @Test void warnsWhenEveryReadIsUndetermined() throws Exception {
        assertEquals(0,run(HEADER+"\n1,Undetermined,Undetermined,50,50,0\n","unassigned"));
        assertTrue(Files.readString(dir.resolve("unassigned/WARNINGS.md")).contains("Every reported PF read is Undetermined"));
        assertTrue(Files.readString(dir.resolve("unassigned/summary.tsv")).contains("run\tall\t1\t50\t0\t50\t0\t0\t0"));
    }
    @Test void rejectsDuplicateAndImpossibleRowsWithoutPartialData() throws Exception {
        String first="1,A,TC,10,8,2\n";
        assertEquals(2,run(HEADER+"\n"+first+first,"dup"));
        assertEquals(2,run(HEADER+"\n"+first+"2,B,AG,10,8,3\n","bad"));
        assertFalse(Files.exists(dir.resolve("bad/summary.tsv")));
        assertFalse(Files.exists(dir.resolve("dup/rows.tsv")));
    }
}
