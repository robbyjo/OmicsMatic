/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MouseMappingCliTest {
    @TempDir Path temp;

    private Path invoke(int code,String name,String... args) throws IOException {
        Path out=temp.resolve(name);
        var argv=new ArrayList<>(List.of(args));
        argv.add("--out");
        argv.add(out.toString());
        var buf=new ByteArrayOutputStream();
        var log=new PrintStream(buf);
        assertEquals(code,MouseMappingCli.run(argv.toArray(String[]::new),log,log),buf::toString);
        String status=Files.readString(out.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":"+code));
        if (code!=0) {
            String reason=code==3 ? "SKIP3" : "FAIL2";
            assertTrue(buf.toString().contains(reason));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(reason));
            assertFalse(Files.exists(out.resolve("aligned.sam")));
        }
        assertFalse(Files.exists(out.resolve("run")));
        return out;
    }

    @Test void missingProgramsAndInputs() throws IOException {
        invoke(3,"missing","mashmap","--runtime",temp.resolve("absent").toString());
        invoke(3,"align","align");
        invoke(3,"index","index");
        invoke(3,"filter","filter","--sam",temp.resolve("missing").toString());
    }
    @Test void badOptions() throws IOException {
        invoke(2,"missing","filter");
        assertEquals(2,MouseMappingCli.run(new String[]{"summarize","--runtime","unknown"},System.out,System.err));
    }
    @Test void noPlacements() throws IOException {
        String one=Files.writeString(temp.resolve("q"),">q\nACGT\n").toString();
        String two=Files.writeString(temp.resolve("t"),">t\nGTAC\n").toString();
        String empty=Files.createFile(temp.resolve("empty.paf")).toString();
        Path out=invoke(0,"summary","summarize","--queries",one,"--targets",two,"--paf",empty);
        assertTrue(Files.readString(out.resolve("queries.tsv")).contains("UNMAPPED"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("NO_RESULT"));
        assertFalse(Files.exists(out.resolve("targets.fa")));
        assertEquals(2,MouseMappingCli.run(new String[]{"index","--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("queries.tsv")).contains("UNMAPPED"));
    }
    @Test void maskOptionalAndUnmappedNotAClaim() throws IOException {
        String s=Files.writeString(temp.resolve("s"),"@SQ\tSN:chr1\tLN:12\nr1\t4\t*\t0\t0\t*\t*\t0\t0\tAC\tII\n").toString();
        Path out=invoke(0,"none","filter","--sam",s);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No --mask"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("NO_RESULT"));
        assertEquals("@SQ\tSN:chr1\tLN:12\n",Files.readString(out.resolve("filtered.sam")));
        invoke(3,"absent","filter","--sam",s,"--mask",temp.resolve("absent.bed").toString());
    }
    @Test void malformedReport() throws IOException {
        String s=Files.writeString(temp.resolve("bad"),"invalid\n").toString();
        Path out=invoke(2,"broken","filter","--sam",s);
        assertFalse(Files.exists(out.resolve("counts.tsv")));
        assertFalse(Files.exists(out.resolve("filtered.sam")));
    }
}
