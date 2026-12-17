/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class TelSeqCliTest {
    @TempDir Path dir;
    private static final String HEADER="@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chr1\tLN:248956422\n";
    private static final String RG="@RG\tID:A\tSM:S1\tLB:L1\n";
    private static final String FORWARD="TTAGGG".repeat(25);
    private static final String REVERSE="CCCTAA".repeat(25);

    private static String read(int index, String seq, int flags, String group) {
        String location=(flags&4)==0 ? "chr1\t10\t0\t"+seq.length()+"M" : "*\t0\t0\t*";
        return "q"+index+"\t"+flags+"\t"+location+"\t*\t0\t0\t"+seq+"\t*"+
                (group==null?"":"\tRG:Z:"+group)+"\n";
    }

    private static String gc(int n) { return "G".repeat(n)+"N".repeat(150-n); }

    private Path run(String sam, int code, String... opts) throws IOException {
        Path input=dir.resolve("human.sam");
        if (sam!=null) Files.writeString(input,sam);
        Path dest=dir.resolve("result");
        var args=new ArrayList<>(List.of("estimate","--input",input.toString(),"--out",dest.toString()));
        args.addAll(List.of(opts));
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log,true,UTF_8)) {
            assertEquals(code,TelSeqCli.run(args.toArray(String[]::new),stream,stream),log.toString(UTF_8));
        }
        if (code!=0) {
            assertTrue(log.toString(UTF_8).contains(code==3?"SKIP3":"FAIL2"));
            assertFalse(Files.exists(dest.resolve("estimates.tsv")));
            assertFalse(Files.exists(dest.resolve("diagnostics.tsv")));
        }
        return dest;
    }

    private static Map<String,String> row(Path dest) throws IOException {
        var rows=Files.readAllLines(dest.resolve("estimates.tsv"));
        String[] columns=rows.get(0).split("\t"), fields=rows.get(1).split("\t");
        Map<String,String> result=new HashMap<>();
        for (int i=0; i<columns.length; i++) result.put(columns[i],fields[i]);
        return result;
    }

    @Test void upstreamTerminalObservationAndBothOrientations() throws IOException {
        Path dest=run(HEADER+RG+read(1,FORWARD,1024,"A")+read(2,REVERSE,4,"A")+read(3,gc(75),4,"A"),0);
        var values=row(dest);
        assertEquals("4",values.get("Total"));
        assertEquals("1",values.get("Mapped"));
        assertEquals("1",values.get("Duplicates"));
        assertEquals("2",values.get("TEL25"));
        assertEquals("4",values.get("GC4"));
        assertEquals("3616.53",values.get("LENGTH_ESTIMATE"));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("twice"));
    }

    @Test void singlePassAndMixedOrientationUseMaximum() throws IOException {
        String mixed="TTAGGG".repeat(6)+"CCCTAA".repeat(6)+"A".repeat(78);
        var values=row(run(HEADER+RG+read(1,mixed,4,"A")+read(2,FORWARD,4,"A")+read(3,gc(75),4,"A"),
                0,"--terminal-record","once"));
        assertEquals("3",values.get("Total"));
        assertEquals("1",values.get("TEL6"));
        assertEquals("0",values.get("TEL12"));
        assertEquals("3616.53",values.get("LENGTH_ESTIMATE"));
    }

    @Test void actualGcDenominatorIncludesAmbiguitiesAndCapacitySkipsBothBins() throws IOException {
        Path dest=run(HEADER+RG+read(1,FORWARD+"TTAGGG",4,"A")+read(2,gc(75),4,"A"),
                0,"--terminal-record","once");
        assertEquals("2",row(dest).get("Total"));
        assertEquals("1",row(dest).get("GC4"));
        assertEquals("UNKNOWN",row(dest).get("LENGTH_ESTIMATE"));
        assertTrue(Files.readString(dest.resolve("diagnostics.tsv")).contains("no_telomeric_reads"));
    }

    @Test void noGcDenominatorIsUnknownEvenWithQualifyingRepeats() throws IOException {
        Path dest=run(HEADER+RG+read(1,"TTAGGG".repeat(10)+"A".repeat(90),4,"A"),0);
        assertEquals("2",row(dest).get("TEL10"));
        assertEquals("UNKNOWN",row(dest).get("LENGTH_ESTIMATE"));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("NO LENGTH ESTIMATES"));
    }

    @Test void undeclaredAndMissingReadGroupsAreExcluded() throws IOException {
        Path dest=run(HEADER+RG+read(1,FORWARD,4,"A")+read(2,FORWARD,4,"X")+read(3,REVERSE,4,null),0);
        assertEquals("1",row(dest).get("Total"));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("Skipped 2 records"));
    }

    @Test void splitSamplesCannotBePooled() throws IOException {
        run(HEADER+RG+"@RG\tID:B\tSM:S2\n"+read(1,FORWARD,4,"A"),2,"--grouping","merge");
    }

    @Test void emptyGroupIsPreservedWithoutEstimate() throws IOException {
        var values=row(run(HEADER+RG,0));
        assertEquals("0",values.get("Total"));
        assertEquals("UNKNOWN",values.get("LENGTH_ESTIMATE"));
    }

    @Test void invalidCutoffFails() throws IOException { run(HEADER,2,"--threshold","26"); }
    @Test void missingFileSkips() throws IOException { run(null,3); }
}
