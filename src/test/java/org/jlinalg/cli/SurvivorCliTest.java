/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SurvivorCliTest {
    @TempDir Path tmp;
    private Path write(String file, String content) throws IOException {
        return Files.writeString(tmp.resolve(file),content);
    }
    private Path list(String names) throws IOException {
        write("a", "##fileformat=VCFv4.2\n");
        write("b", "##fileformat=VCFv4.2\n");
        return write("input.tsv", "label\tpath\n" + names);
    }
    private int run(String... args) {
        var log = new PrintStream(new ByteArrayOutputStream());
        return SurvivorCli.run(args,log,log);
    }
    @Test void exactVersionSettings() throws IOException {
        assertEquals("10 1 1 1 0 50", String.join(" ",SurvivorCli.profile("p102-paper").options()));
        assertEquals("100 1 1 -1 -1 50", String.join(" ",SurvivorCli.profile("p102-script").options()));
        assertEquals("100 -1 1 1 -1 -1", String.join(" ",SurvivorCli.profile("p102-contigs").options()));
        assertEquals("1.0.3",SurvivorCli.profile("p102-reads").version());
        assertEquals("1.0.6",SurvivorCli.profile("p248").version());
        assertEquals(List.of("cuteSV","pbsv","Sniffles","SVIM","SyRI"),SurvivorCli.profile("p248").order());
        assertEquals(2,SurvivorCli.profile("p248").minSupport());
        assertThrows(IOException.class,() -> SurvivorCli.profile("p102"));
    }
    @Test void checkListOrderAndIdentity() throws IOException {
        var p = SurvivorCli.profile("p102-paper");
        assertEquals(tmp.resolve("b"),SurvivorCli.sources(list("contig\ta\npacbio\tb\n"),p).get(1).path());
        for (String lines : List.of("pacbio\ta\ncontig\tb\n","contig\ta\npacbio\t./a\n","contig\ta\ncontig\tb\n",
                "contig\ta\n","contig\ta\npacbio\tb\textra\n"))
            assertThrows(IOException.class,() -> SurvivorCli.sources(list(lines),p));
    }
    @Test void noRuntimeAndNoPartialResults() throws IOException {
        Path out = tmp.resolve("out");
        assertEquals(3,run("merge","--profile","p102-script","--inputs",
                list("contig\ta\npacbio\tb\n").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("skipped"));
        assertFalse(Files.exists(out.resolve("merged.vcf")));
        assertFalse(Files.exists(out.resolve("run")));
        assertEquals(2,run("merge","--out",out.toString()));
    }
    @Test void badSettings() throws IOException {
        assertEquals(0,run("merge","--help"));
        assertEquals(2,run("merge","--out",tmp.resolve("failed").toString(),"--profile","p102"));
        assertTrue(Files.readString(tmp.resolve("failed/WARNINGS.md")).contains("FAIL2"));
        assertEquals(2,run("merge","--impute","1"));
    }
    @Test void stagedFiles() throws IOException {
        Path gzip = tmp.resolve("a.dat");
        String line = "x".repeat(65535);
        try (var z = new GZIPOutputStream(Files.newOutputStream(gzip))) {
            z.write((line+"\r\n2\n").getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        Path dest = tmp.resolve("plain");
        SurvivorCli.stage(gzip,dest);
        assertEquals(line+"\n2\n",Files.readString(dest));
        assertThrows(IOException.class,() -> SurvivorCli.stage(gzip,dest));
        for (String value : List.of("abc","abc\r","a\rb\n","a\0b\n",""))
            assertThrows(IOException.class,() -> SurvivorCli.stage(write("bad",value),tmp.resolve("f"+value.length()+"_"+value.hashCode())));
    }
    @Test void checkParserLog() throws IOException {
        var meta = List.of(new SurvivorInput.Summary("S",5,0),new SurvivorInput.Summary("S",1,0));
        String ok = "merging entries: 3\nmerging entries: 1\n";
        assertEquals(List.of(3L,1L),SurvivorCli.counts(write("log",ok),meta));
        for (String log : List.of(ok+ok,ok+"ERROR\n","",ok.replace("3","6"),ok.replace("1","-1")))
            assertThrows(IOException.class,() -> SurvivorCli.counts(write("log",log),meta));
    }
    @Test void rejectBadReceiptBeforeExecution() throws IOException {
        write("SURVIVOR","invalid");
        write("LICENSE","invalid");
        write("runtime.tsv","1.0.3\n");
        assertThrows(IOException.class,() -> SurvivorCli.runtime(tmp,"1.0.3",new ArrayList<>(),new HashMap<>()));
    }
}
