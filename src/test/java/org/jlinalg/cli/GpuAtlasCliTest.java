/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class GpuAtlasCliTest {
    @TempDir Path dir;
    private Path file(String s) throws IOException {
        return Files.writeString(dir.resolve("points.tsv"),s);
    }
    private int run(String... args) {
        var p=new PrintStream(new ByteArrayOutputStream());
        return GpuAtlasCli.run(args,p,p);
    }
    private Path ref() throws IOException {
        var s=new StringBuilder("id\tx\n");
        for (int i=0;i<100;i++) s.append("r").append(i).append('\t').append(i).append('\n');
        return file(s.toString());
    }
    @ParameterizedTest
    @ValueSource(strings={"","id\tx\n","x\ty\na\t1\n","id\na\n","id\tx\na\n","id\tx\n\t1\n",
        "id\tx\na\t1\na\t2\n","id\tx\na\tNaN\n","id\tx\na\tInfinity\n","id\tx\na\t1e141\n",
        "id\tx\na\tb\n","id\t \na\t1\n","id\tid\na\t1\n","id\tx\tx\na\t0\t1\n"})
    void rejectsAmbiguousCoordinates(String v) throws IOException {
        Path p=file(v);
        assertThrows(Exception.class,()->GpuAtlasCli.read(p,false));
    }
    @Test void preservesOrder() throws IOException {
        var a=GpuAtlasCli.read(file("cell\tpc2\tpc1\nz\t2\t-1\na\t4\t0\n"),false);
        assertEquals(List.of("z","a"),a.ids());
        assertArrayEquals(new String[]{"pc2","pc1"},a.features());
        assertArrayEquals(new double[]{2,-1},a.x()[0]);
    }
    private String pcs() {
        String line="id";
        for (int i=0;i<20;i++) line+="\tPC"+i;
        return line+"\na";
    }
    @Test void cosineNormalization() throws IOException {
        var a=GpuAtlasCli.read(file(pcs()+"\t3\t4"+"\t0".repeat(18)+"\n"),true);
        assertEquals(0.6,a.x()[0][0],1e-15);
        assertEquals(0.8,a.x()[0][1],1e-15);
    }
    @Test void rejectZeroVector() throws IOException {
        var p=file(pcs()+"\t0".repeat(20)+"\n");
        assertThrows(IOException.class,()->GpuAtlasCli.read(p,true));
    }
    @Test void requiresStudyDimensions() throws IOException {
        Path p=file("id\tpc\na\t2\n");
        assertThrows(IOException.class,()->GpuAtlasCli.read(p,true));
    }
    @ParameterizedTest
    @ValueSource(strings={"a\tA\n","b\tA\na\tB\n","a\tA\nb\tC\n","a\tA\nb\tB\nc\tA\n","id\tlabel\na\tA\nb\tB\n"})
    void rejectMismatchedLabels(String v) throws IOException {
        var ref=GpuAtlasCli.read(file("id\tx\na\t2\nb\t3\n"),false);
        var order=Files.writeString(dir.resolve("o"),"A\nB\n");
        var pairs=Files.writeString(dir.resolve("p"),v);
        assertThrows(IOException.class,()->GpuAtlasCli.labels(pairs,order,ref,dir));
    }
    @Test void invalidOrder() throws IOException {
        var p=Files.writeString(dir.resolve("labels"),"a\tA\n");
        var order=Files.writeString(dir.resolve("order"),"A\nA\n");
        var ref=GpuAtlasCli.read(file("id\tx\na\t2\n"),false);
        assertThrows(IOException.class,()->GpuAtlasCli.labels(p,order,ref,dir));
    }
    @Test void missing() throws IOException {
        var out=dir.resolve("out");
        assertEquals(3,run("map","--mapping",dir.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(out.resolve("query-weights.tsv")));
    }
    @Test void optionsCannotMix() {
        assertEquals(2,run("map","--mapping","x","--reference","y","--out",dir.resolve("out").toString()));
    }
    @Test void tooFewRows() throws IOException {
        var ref=file("id\tx\na\t0\n");
        assertEquals(2,run("map","--reference",ref.toString(),"--query",ref.toString(),"--out",dir.resolve("result").toString()));
    }
    @Test void featureMismatch() throws IOException {
        var p=Files.writeString(dir.resolve("q"),"id\ty\nq\t1\n");
        assertEquals(2,run("map","--reference",ref().toString(),"--query",p.toString(),"--out",dir.resolve("out").toString()));
        assertFalse(Files.exists(dir.resolve("out/reference-neighbors.tsv")));
    }
    @Test void noOverwrite() throws IOException {
        file("keep");
        assertEquals(2,run("map","--mapping","d","--out",dir.toString()));
        assertEquals("keep",Files.readString(dir.resolve("points.tsv")));
    }
    @Test void helpAndOperation() {
        assertEquals(0,run("--help"));
        assertEquals(2,run("auto"));
    }
}
