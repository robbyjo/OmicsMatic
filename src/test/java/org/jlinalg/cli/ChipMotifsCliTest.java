/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ChipMotifsCliTest {
    @TempDir Path temp;

    private Path invoke(int code,String name,String... args) throws IOException {
        Path out=temp.resolve(name);
        var argv=new ArrayList<>(List.of(args));
        argv.add("--out");
        argv.add(out.toString());
        var buf=new ByteArrayOutputStream();
        var log=new PrintStream(buf);
        assertEquals(code,ChipMotifsCli.run(argv.toArray(String[]::new),log,log),buf::toString);
        String status=Files.readString(out.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":"+code));
        if (code!=0) {
            String reason=code==3 ? "SKIP3" : "FAIL2";
            assertTrue(buf.toString().contains(reason));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(reason));
            assertFalse(Files.exists(out.resolve("reports")));
        }
        assertFalse(Files.exists(out.resolve("run")));
        return out;
    }

    @Test void unavailableToolOrInput() throws IOException {
        invoke(3,"missing","chip","--runtime",temp.resolve("absent").toString());
        invoke(3,"mask","peaks","--peaks",temp.resolve("missing").toString());
        invoke(3,"private","dreme");
    }

    @Test void explicitBoundsAndOptions() throws IOException {
        invoke(2,"min","streme","--maxw","30");
        invoke(2,"bounds","streme","--minw","24","--maxw","23");
        invoke(2,"width","streme","--minw","8","--maxw","31");
        assertEquals(2,ChipMotifsCli.run(new String[]{"dreme","--maxw","18"},System.out,System.err));
    }

    @Test void noPairsPreservesAuditAndNeverOverwrites() throws IOException {
        String peaks=Files.writeString(temp.resolve("peaks.bed"),"a\t1\t25\tx\t5\t.\t1\t2\t3\t10\n").toString();
        String sizes=Files.writeString(temp.resolve("sizes"),"a\t2000\n").toString();
        String mask=Files.writeString(temp.resolve("mask.bed"),"a\t0\t1\n").toString();
        Path out=invoke(0,"edges","peaks","--peaks",peaks,"--sizes",sizes,"--blacklist",mask);
        assertTrue(Files.readString(out.resolve("pairs.tsv")).contains("BOUNDS"));
        String status=Files.readString(out.resolve("analysis-status.json"));
        assertTrue(status.contains("NO_RESULT"));
        assertEquals(2,ChipMotifsCli.run(new String[]{"dreme","--out",out.toString()},System.out,System.err));
        assertEquals(status,Files.readString(out.resolve("analysis-status.json")));
    }

    @Test void stageFailureOverridesZeroProcessStatus() throws IOException {
        Path log=temp.resolve("progress_log.txt");
        Files.writeString(log,"  name: dreme  status: 1  time: 0.01\nDone\n");
        assertTrue(assertThrows(IOException.class,()->ChipMotifRun.pipeline(temp)).getMessage().contains("dreme"));
        Files.writeString(log,"  name: dreme  status: 0  time: 0.01\nDone\n");
        assertTrue(assertThrows(IOException.class,()->ChipMotifRun.pipeline(temp)).getMessage().contains("Incomplete"));
    }

    @Test void windows() throws IOException {
        Path fa=temp.resolve("input.fa");
        Files.writeString(fa,">p\n"+"N".repeat(100)+"\n");
        assertEquals(1,ChipMotifRun.checkFasta(fa,true,100));
        assertThrows(IOException.class,()->ChipMotifRun.checkFasta(fa,true,200));
        Files.writeString(fa,">p\nNNNN\n>p second\nNNNN\n");
        assertThrows(IOException.class,()->ChipMotifRun.checkFasta(fa,false,4));
        Files.writeString(fa,">p\nNNNN\n>x\nNN\n");
        assertThrows(IOException.class,()->ChipMotifRun.checkFasta(fa,false,4));
    }
}
