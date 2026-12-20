/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class DoradoCliTest {
    @TempDir Path tmp;
    private final ByteArrayOutputStream log=new ByteArrayOutputStream();
    private final PrintStream stream=new PrintStream(log);

    private void fail(int code,String... args) throws IOException {
        var dest=tmp.resolve("new results");
        var list=new ArrayList<>(List.of("dorado","6ma","--out",dest.toString(),"--no-log","--no-config"));
        list.addAll(List.of(args));
        assertEquals(code,JLinAlgCli.run(list.toArray(String[]::new),stream,stream),log::toString);
        String status=Files.readString(dest.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":"+code));
        assertTrue(status.contains(code==3?"skipped":"failed"));
        String marker=code==3?"SKIP3":"FAIL2";
        assertTrue(log.toString().contains(marker));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
        for (String n:List.of("work","summary.tsv","calls.bam")) assertFalse(Files.exists(dest.resolve(n)));
    }
    private Path signal(String n) throws IOException {
        byte[] magic={(byte)0x8b,'P','O','D',13,10,26,10};
        Path p=tmp.resolve(n);
        try (var out=Files.newOutputStream(p)) {
            out.write(magic);
            out.write(1);
            out.write(magic);
        }
        return p;
    }

    @Test void missingSignal() throws IOException {
        fail(3,"--input",tmp.resolve("absent.pod5").toString());
    }
    @Test void missingRuntime() throws IOException {
        fail(3,"--input",signal("sample.pod5").toString(),"--fasta",
                Files.writeString(tmp.resolve("a.fa"),">c\nACTG\n").toString());
        assertTrue(log.toString().contains("--executable"));
    }
    @Test void unsupportedBackend() throws IOException { fail(2,"--device","bogus"); }
    @Test void unsupportedBatch() throws IOException { fail(2,"--batch-size","-1"); }
    @Test void banner() throws IOException {
        assertEquals("0.7.2+9ac85c65",DoradoCli.release("[date] [info] Running: \"--version\"\r\n0.7.2+9ac85c65\r\n"));
        assertEquals("0.7.2",DoradoCli.release("0.7.2\n"));
        for (String s:List.of("","0.7.20","0.7.1+9ac85c65","0.7.2\n5.0.0","0.7.2 beta","prefix0.7.2"))
            assertThrows(IOException.class,()->DoradoCli.release(s));
    }
    @Test void dictionaryOrder() throws IOException {
        Path p=Files.writeString(tmp.resolve("ref.fa"),">z description\nacgt\nryn\n>a\nTG\n");
        var d=DoradoCli.dictionary(p);
        assertEquals(List.of("z","a"),List.copyOf(d.keySet()));
        assertEquals(Map.of("z",7,"a",2),d);
    }
    @Test void badReference() {
        for (String s:List.of("","AGT\n",">c\n",">c\nA\n>c\nC\n",">c\nX\n",">\nAC\n"))
            assertThrows(IOException.class,()->DoradoCli.dictionary(Files.writeString(tmp.resolve("r.fa"),s)));
    }
    @Test void signalSet() throws IOException {
        assertThrows(NoSuchFileException.class,()->DoradoCli.signals(tmp));
        var a=signal("b.pod5");
        assertEquals(Map.of("b.pod5",FollowupSupport.hash(a)),DoradoCli.signals(a));
        signal("a.pod5");
        assertEquals(List.of("a.pod5","b.pod5"),List.copyOf(DoradoCli.signals(tmp).keySet()));
        Files.write(tmp.resolve("b.fast5"),new byte[]{1});
        assertThrows(IOException.class,()->DoradoCli.signals(tmp));
    }
    @Test void corruptSignal() throws IOException {
        Path f=signal("a.pod5");
        byte[] good=Files.readAllBytes(f);
        for (int i:new int[]{0,good.length-1}) {
            byte[] bad=good.clone();
            bad[i]^=1;
            Files.write(f,bad);
            assertThrows(IOException.class,()->DoradoCli.signals(f));
        }
    }
    @Test void nestedSignal() throws IOException {
        Files.createDirectory(tmp.resolve("more"));
        signal("a.pod5");
        assertThrows(IOException.class,()->DoradoCli.signals(tmp));
    }
    @Test void noOverwrite() throws IOException {
        Path proof=Files.writeString(tmp.resolve("kept"),"kept");
        assertEquals(2,DoradoCli.run(new String[]{"6ma","--out",tmp.toString()},stream,stream));
        assertEquals("kept",Files.readString(proof));
    }
    @Test void helpAndMode() {
        assertEquals(0,DoradoCli.run(new String[]{"--help"},stream,stream));
        for (String s:List.of("SKIP3","FAIL2","NO_RESULT","0.7.2","--executable","--models",DoradoModels.MOD))
            assertTrue(log.toString().contains(s));
        assertEquals(2,DoradoCli.run(new String[]{"5mc"},stream,stream));
    }
}
