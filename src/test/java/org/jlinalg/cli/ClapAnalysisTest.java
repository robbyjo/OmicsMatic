/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class ClapAnalysisTest {
    @TempDir Path dir;

    private Path compressed(String name,String content) throws IOException {
        Path p=dir.resolve(name+".gz");
        try (var out=new GZIPOutputStream(Files.newOutputStream(p))) {
            out.write(content.getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        return p;
    }

    @Test void pairsMustAgree() throws IOException {
        Path r1=compressed("left","@a/1\nACT\n+\nIII\n@b 1:N\nG\n+\nI\n");
        Path r2=compressed("right","@a/2\nGT\n+\nII\n@b 2:N\nC\n+\nI\n");
        assertEquals(2,ClapAlignment.pairs(r1,r2));
        assertThrows(IOException.class,()->ClapAlignment.pairs(r1,r1));
        assertThrows(IOException.class,()->ClapAlignment.pairs(r2,r1));
        int index=0;
        for (String bad:List.of("@wrong\nG\n+\nI\n","@a/2\nG\n+\nI\n","@a/2\nGG\n+\nI\n",
                "@a/2\nG\nx\nI\n","@\nG\n+\nI\n","@a/2\nG\n+\n")) {
            Path file=compressed("bad"+(index++),bad);
            assertThrows(IOException.class,()->ClapAlignment.pairs(r1,file));
        }
    }

    @Test void wrongCasavaMate() throws IOException {
        Path one=compressed("one","@a 1:N:0:X\nCG\n+\nII\n");
        Path wrong=compressed("other","@a 1:N:0:X\nCA\n+\nII\n");
        assertThrows(IOException.class,()->ClapAlignment.pairs(one,wrong));
        Path wrongSuffix=compressed("wrong-suffix","@a LH:1234/1\nTC\n+\nII\n");
        assertThrows(IOException.class,()->ClapAlignment.pairs(one,wrongSuffix));
    }

    @Test void rejectSameMateBeforeStaging() throws IOException {
        Path one=compressed("one","@a\nCC\n+\nII\n");
        Path dest=dir.resolve("same");
        String[] cmd={"align","--r1",one.toString(),"--r2",one.toString(),"--runtime",dir.toString(),
                "--star-index",dir.toString(),"--repeat-index","rna","--out",dest.toString()};
        assertEquals(2,ClapAnalysisCli.run(cmd));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("distinct mates"));
    }

    @Test void emptyPairs() throws IOException {
        assertEquals(0,ClapAlignment.pairs(compressed("e",""),compressed("f","")));
    }

    @Test void helpAndOptions() {
        assertEquals(0,ClapAnalysisCli.run(new String[]{"--help"}));
        assertEquals(2,ClapAnalysisCli.run(new String[]{"wrong"}));
        assertEquals(2,ClapAnalysisCli.run(new String[]{"align","--r1","sample"}));
        assertEquals(2,ClapAnalysisCli.run(new String[]{"enrich","--bam","sample"}));
    }

    @Test void skipWhenInstallationMissing() throws IOException {
        Path a=compressed("a","@one\nC\n+\nI\n"),b=compressed("b","@one\nC\n+\nI\n");
        Path dest=dir.resolve("result");
        String[] command={"align","--r1",a.toString(),"--r2",b.toString(),"--runtime",dir.resolve("missing").toString(),
                "--star-index",dir.toString(),"--repeat-index","rna","--out",dest.toString()};
        assertEquals(3,ClapAnalysisCli.run(command));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(dest.resolve("unique.bam")));
        assertFalse(Files.exists(dest.resolve("run")));
        assertEquals(2,ClapAnalysisCli.run(command));
    }

    @Test void badBamDoesNotPublishTables() throws IOException {
        Path bad=Files.writeString(dir.resolve("reads.bam"),"text");
        Path genes=Files.writeString(dir.resolve("genes.bed"),"I\t0\t100\tg\n");
        Path output=dir.resolve("test");
        assertEquals(2,ClapAnalysisCli.run(new String[]{"windows","--bam",bad.toString(),
                "--genes",genes.toString(),"--out",output.toString()}));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("FAIL2"));
        assertFalse(Files.exists(output.resolve("windows.tsv")));
    }
}
