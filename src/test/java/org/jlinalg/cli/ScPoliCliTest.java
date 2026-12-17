/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class ScPoliCliTest {
    @TempDir Path dir;
    final ByteArrayOutputStream text=new ByteArrayOutputStream();
    private static String indices(int first) {
        return IntStream.range(first,first+100).mapToObj(Integer::toString).collect(Collectors.joining("\t"));
    }
    private int run(String... args) {
        var p=new PrintStream(text);
        return ScPoliCli.run(args,p,p);
    }
    private void graph(int cut) throws IOException {
        Files.writeString(dir.resolve("labels.txt"),"Z\nA\n");
        var names=new StringBuilder();
        for (int i=0;i<100;i++) names.append("cell").append(i).append(i<cut?"\tZ\n":"\tA\n");
        Files.writeString(dir.resolve("reference-labels.tsv"),names.toString());
        Files.writeString(dir.resolve("reference-neighbors.tsv"),(indices(0)+"\n").repeat(100));
        Files.writeString(dir.resolve("query-ids.txt"),"q1\n");
        Files.writeString(dir.resolve("query-neighbors.tsv"),indices(0)+"\n");
    }
    @Test void score() {
        assertEquals(0,ScPoliCli.weight(new int[]{0,1},new int[]{3,4}));
        assertEquals(1,ScPoliCli.weight(new int[]{1,2},new int[]{1,2}));
        assertEquals(1.0/9,ScPoliCli.weight(new int[]{0,1},new int[]{1,2}),1e-15);
    }
    @Test void sortAscending() throws IOException {
        var ids=IntStream.range(0,100).mapToObj(i->Integer.toString(99-i)).collect(Collectors.joining("\t"));
        assertArrayEquals(IntStream.range(0,100).toArray(),ScPoliCli.neighbors(ids,100));
    }
    @Test void outOfRange() { assertThrows(IOException.class,()->ScPoliCli.neighbors(indices(1),100)); }
    @Test void negative() { assertThrows(IOException.class,()->ScPoliCli.neighbors(indices(-1),100)); }
    @Test void repeated() { assertThrows(IOException.class,()->ScPoliCli.neighbors(indices(0).replaceFirst("0","1"),100)); }
    @Test void missing() { assertThrows(IOException.class,()->ScPoliCli.neighbors("0\t1",100)); }
    @Test void firstMaximum() throws IOException {
        graph(50);
        var w=new ArrayList<String>();
        assertEquals(1,ScPoliCli.transfer(dir,w));
        assertEquals("q1\tZ\t50.0\ttrue",Files.readAllLines(dir.resolve("predictions.tsv")).get(1));
        assertTrue(w.get(0).contains("tied"));
    }
    @Test void noNormalization() throws IOException {
        graph(31);
        var w=new ArrayList<String>();
        assertEquals(1,ScPoliCli.transfer(dir,w));
        assertEquals("q1\tA\t69.0\tfalse",Files.readAllLines(dir.resolve("predictions.tsv")).get(1));
        assertTrue(w.isEmpty());
    }
    @Test void alignment() throws IOException {
        graph(50); Files.writeString(dir.resolve("query-ids.txt"),"q1\nq2\n");
        assertThrows(IOException.class,()->ScPoliCli.transfer(dir,new ArrayList<>()));
    }
    @Test void duplicateCategories() throws IOException {
        graph(40);Files.writeString(dir.resolve("labels.txt"),"A\nA\n");
        assertThrows(IOException.class,()->ScPoliCli.transfer(dir,new ArrayList<>()));
    }
    @Test void unmappedCategory() throws IOException {
        graph(20);Files.writeString(dir.resolve("labels.txt"),"A\nC\n");
        assertThrows(IOException.class,()->ScPoliCli.transfer(dir,new ArrayList<>()));
    }
    @Test void noImplicitCorrection() throws IOException {
        Path out=dir.resolve("out");
        assertEquals(2,run("map","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--neighbors exact"));
        assertFalse(Files.exists(out.resolve("predictions.tsv")));
    }
    @Test void noPython() throws IOException {
        Path out=dir.resolve("out");
        assertEquals(3,run("fit","--reference",dir.resolve("ref").toString(),"--python",dir.resolve("none").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(out.resolve("model")));
    }
    @Test void refuseToOverwrite() throws IOException {
        Files.writeString(dir.resolve("keep"),"user");
        assertEquals(2,run("fit","--out",dir.toString()));
        assertEquals("user",Files.readString(dir.resolve("keep")));
    }
    @Test void helpMentionsTrust() {
        assertEquals(0,run("--help"));
        assertTrue(text.toString().contains("pickle"));
    }
}
