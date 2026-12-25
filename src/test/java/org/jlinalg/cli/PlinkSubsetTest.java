/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import static org.junit.jupiter.api.Assertions.*;

class PlinkSubsetTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream err = new ByteArrayOutputStream();
    private static final String BIM = "6 a 0 10 A T\n6 b 0 11 C T\n6 c 0 12 G A\n6 d 0 13 G C\n";
    private static final String FAM = "f s 0 0 1 2\ng s 0 0 1 1\nf t s 0 2 -9\nf u 0 0 0 -9\n";

    @BeforeEach void create() throws Exception {
        file("panel.bim",BIM);
        file("panel.fam",FAM);
        Files.write(dir.resolve("panel.bed"),new byte[]{108,27,1,(byte)228,42,0,27});
    }

    private String file(String path,String value) throws IOException {
        return Files.writeString(dir.resolve(path),value).toString();
    }

    private int run(String name,String... options) {
        var args = new ArrayList<>(List.of("--task","subset","--genome-build","GRCh38",
                "--bfile",dir.resolve("panel").toString(),"--out",dir.resolve(name).toString()));
        args.addAll(List.of(options));
        err.reset();
        return PlinkToolsCli.run(args.toArray(String[]::new),new PrintStream(OutputStream.nullOutputStream()),
                new PrintStream(err));
    }

    @Test void preservesAllelesPedigreeAndMissingCalls() throws Exception {
        assertEquals(0,run("ok","--keep",file("keep","f t\ng s\nf s\nf missing\n"),
                "--remove",file("remove","f s\n"),"--extract",file("ex","d\nabsent\na\nb\n"),
                "--exclude",file("drop","b\n")),err.toString());
        assertEquals("g s 0 0 1 1\nf t s 0 2 -9\n",Files.readString(dir.resolve("ok/panel.fam")));
        assertEquals("6 a 0 10 A T\n6 d 0 13 G C\n",Files.readString(dir.resolve("ok/panel.bim")));
        assertArrayEquals(new byte[]{108,27,1,9,6},Files.readAllBytes(dir.resolve("ok/panel.bed")));
        assertTrue(err.toString().contains("Unmatched --keep"));
        assertTrue(err.toString().contains("Unmatched --extract"));
        assertTrue(Files.readString(dir.resolve("ok/unmatched.tsv")).contains("absent"));
        assertTrue(Files.readString(dir.resolve("ok/selection.tsv")).contains("variants_kept\t2"));
    }

    @Test void rangeEndpointsAndOverlapCountOnce() throws Exception {
        var path = dir.resolve("ranges.gz");
        try (var out = new GZIPOutputStream(Files.newOutputStream(path))) {
            out.write("chr6 11 12 x\n6 11 11 y\n".getBytes());
        }
        assertEquals(0,run("ok","--exclude-range",path.toString()),err.toString());
        assertEquals(FAM,Files.readString(dir.resolve("ok/panel.fam")));
        assertArrayEquals(new byte[]{108,27,1,(byte)228,27},Files.readAllBytes(dir.resolve("ok/panel.bed")));
        assertTrue(Files.readString(dir.resolve("ok/selection.tsv")).contains("variants_excluded_by_range\t2"));
        assertEquals(0,run("elsewhere","--exclude-range",file("other","1 1 3 x\n")));
        assertTrue(err.toString().contains("No variants intersected"));
    }

    @Test void rejectsAmbiguousAndEmptySelectionsWithoutPartialOutputs() throws Exception {
        assertEquals(2,run("none"));
        assertEquals(2,run("dup","--extract",file("dups","a\na\n")));
        assertEquals(2,run("empty","--extract",file("ids","not_in_bim\n")));
        assertEquals(2,run("fam","--keep",file("ids2","s\n")));
        assertEquals(2,run("empty2","--remove",file("ids3","f s\ng s\nf t\nf u\n")));
        assertEquals(2,run("range","--exclude-range",file("interval","6 0 12 zero\n")));
        file("panel.bim",BIM.replace("6 d ","6 a "));
        assertEquals(2,run("amb","--extract",file("one","a\n")));
        for (String name : List.of("none","dup","empty","fam","empty2","range","amb")) {
            for (String ext : List.of("bed","bim","fam"))
                assertFalse(Files.exists(dir.resolve(name+"/panel."+ext)));
            assertTrue(Files.readString(dir.resolve(name+"/WARNINGS.md")).contains("FAIL2"));
        }
    }

    @Test void incompleteOrBrokenTrioCannotPass() throws Exception {
        Files.write(dir.resolve("panel.bed"),new byte[]{108,27,1,0});
        String list = file("ids","a\n");
        assertEquals(2,run("bad","--extract",list));
        Files.delete(dir.resolve("panel.bed"));
        assertEquals(3,run("missing","--extract",list));
        assertTrue(err.toString().contains("SKIP3"));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("Restore"));
        assertFalse(Files.exists(dir.resolve("missing/panel.bed")));
    }
}
