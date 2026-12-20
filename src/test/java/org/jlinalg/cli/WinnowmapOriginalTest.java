/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class WinnowmapOriginalTest {
    @TempDir Path dir;

    @Test void namespacePublishesThreeDistinctOperations() {
        var capture=new ByteArrayOutputStream();
        try(var ps=new PrintStream(capture)) {
            assertEquals(0,JLinAlgCli.run(new String[]{"winnowmap","--help","--no-log","--no-config"},ps,ps));
            for(String op:new String[]{"align-original","repeats-original","winnowmap support"})
                assertTrue(capture.toString().contains(op),op);
            assertEquals(2,WinnowmapOriginal.run(new String[]{"build"},ps,ps));
        }
    }
    @Test void appendsDiagnosticsFromMultipleUpstreamProcesses() throws Exception {
        String launcher=Path.of(System.getProperty("java.home"),"bin","java").toString();
        Path log=dir.resolve("upstream.log");
        WinnowmapOriginal.invoke(java.util.List.of(launcher,"-version"),dir,null,log,30);
        String first=Files.readString(log);assertFalse(first.isBlank());
        WinnowmapOriginal.invoke(java.util.List.of(launcher,"-version"),dir,null,log,30);
        assertEquals(first+first,Files.readString(log));
    }
    @Test void acceptsOnlyMatchingKmerLengthsAndPositiveCounts() throws Exception {
        var list=dir.resolve("repeat.txt");
        Files.writeString(list,"AAAAAAAAAAAAAAA\t7\nACGTACGTACGTACG 1\n");
        assertEquals(2,WinnowmapOriginal.repeatRows(list,15));
        assertThrows(IOException.class,()->WinnowmapOriginal.repeatRows(list,19));
        for (String row:new String[]{"AAAAAAAAAAAAAAN 8","AAAAAAAAAAAAAAA 0","AAAAAAAAAAAAAAA",
                                     "AAAAAAAAAAAAAAA 1.5","AAAAAAAAAAAAAAA 1 3"}) {
            Files.writeString(list,row+"\n");assertThrows(IOException.class,()->WinnowmapOriginal.repeatRows(list,15),row);
        }
        Files.writeString(list,"");assertEquals(0,WinnowmapOriginal.repeatRows(list,15));
    }
    @Test void missingExecutableIsActionableAndProducesNoAlignment() throws Exception {
        var fa=dir.resolve("one.fa");Files.writeString(fa,">one\nACGTACGTACGTACGTACGT\n");
        var rep=dir.resolve("repeat.txt");Files.writeString(rep,"ACGTACGTACGTACG\t1\n");
        var out=dir.resolve("out");
        try(var ps=new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(3,JLinAlgCli.run(new String[]{"winnowmap","align-original","--reference",fa.toString(),
                    "--query",fa.toString(),"--repeats",rep.toString(),"--executable",dir.resolve("not-installed").toString(),
                    "--preset","map-pb","--out",out.toString(),"--no-log","--no-config"},ps,ps));
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Cannot start"));
        assertFalse(Files.exists(out.resolve("alignments.paf")));
    }
    @Test void refusesIncompatibleCounterAndPresetParameters() throws Exception {
        var ref=dir.resolve("ref.fa");Files.writeString(ref,">a\nAACGTT\n");
        try(var ps=new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(2,WinnowmapOriginal.run(new String[]{"repeats-original","--reference",ref.toString(),
                    "--k","16","--out",dir.resolve("k").toString()},ps,ps));
            assertEquals(2,WinnowmapOriginal.run(new String[]{"repeats-original","--reference",ref.toString(),
                    "--distinct","1","--out",dir.resolve("q").toString()},ps,ps));
            assertEquals(2,WinnowmapOriginal.run(new String[]{"align-original","--reference",ref.toString(),
                    "--preset","map-hifi","--out",dir.resolve("bad-preset").toString()},ps,ps));
            assertEquals(3,WinnowmapOriginal.run(new String[]{"repeats-original","--reference",dir.resolve("missing").toString(),
                    "--out",dir.resolve("absent").toString()},ps,ps));
        }
    }
}
