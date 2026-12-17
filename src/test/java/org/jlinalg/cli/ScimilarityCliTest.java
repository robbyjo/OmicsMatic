/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class ScimilarityCliTest {
    @TempDir Path tmp;
    Path x,model,emb,labels,tree,out;
    private final ByteArrayOutputStream msg=new ByteArrayOutputStream();
    private int run(String... args) {
        var ps=new PrintStream(msg);
        return ScimilarityCli.run(args,ps,ps);
    }
    private int embed(int overlap) {
        return run("embed","--counts",x.toString(),"--model",model.toString(),
                "--min-overlap",String.valueOf(overlap),"--out",out.toString());
    }
    private int bench(String rule) {
        return run("benchmark","--embedding",emb.toString(),"--labels",labels.toString(),
                "--ontology",tree.toString(),"--distance","euclidean","--between",rule,"--out",out.toString());
    }
    private List<String> read(String name) throws IOException {return Files.readAllLines(out.resolve(name));}
    @BeforeEach void fixture() throws IOException {
        x=tmp.resolve("counts");model=tmp.resolve("model");emb=tmp.resolve("emb");
        labels=tmp.resolve("labels");tree=tmp.resolve("tree");out=tmp.resolve("out");
        Files.writeString(x,"cell\tb\tunused\ta\nfirst\t2\t10\t0\nsecond\t0\t0\t4\n");
        try (var s=new DataOutputStream(Files.newOutputStream(model))) {
            s.writeLong(0x5343494530333000L);s.writeInt(2);s.writeInt(2);
            s.writeUTF("a");s.writeUTF("b");s.writeInt(2);
            for (float v:new float[]{-1,0,0,1, 0,0, 1,1, 0,0, 0,0, 1,1, 0.1f}) s.writeFloat(v);
            s.writeInt(2);
            for (float v:new float[]{1,0,0,1,0,0}) s.writeFloat(v);
        }
        Files.writeString(emb,"cell\tz\na\t1\nb\t2\nc\t3\nd\t7\ne\t8\nf\t5\n");
        Files.writeString(labels,"cell\tstudy\ttype\tcluster\nf\tY\troot\tB\nb\tX\tchild\tA\n"
                +"c\tX\tchild\tA\nd\tY\tother\tB\na\tX\tfirst\tA\ne\tY\tother\tB\n");
        Files.writeString(tree,"child\tparent\nfirst\troot\nchild\tmiddle\nmiddle\tfirst\nother\troot\n");
    }
    @Test void alignmentAndActivation() throws IOException {
        assertEquals(0,embed(2),msg::toString);
        var rows=read("embedding.tsv");
        assertEquals("first\t0.0\t1.0",rows.get(1));
        assertEquals("second\t-1.0\t0.0",rows.get(2));
        assertTrue(read("cells.tsv").get(1).contains("2.0\t10.0"));
    }
    @Test void tooLittleOverlap() throws IOException {
        assertEquals(2,embed(3));assertFalse(Files.exists(out.resolve("embedding.tsv")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("FAIL2"));
    }
    @Test void missingInput() throws IOException {
        Files.delete(x);assertEquals(3,embed(2));assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
    }
    @Test void blankLibrary() throws IOException {
        Files.writeString(x,"cell\ta\tb\nz\t0\t0\n");
        assertEquals(0,embed(2));assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("zero aligned"));
    }
    @Test void truncatedCheckpoint() throws IOException {Files.write(model,new byte[]{1});assertEquals(2,embed(2));}
    @Test void negative() throws IOException {Files.writeString(x,"cell\ta\tb\nz\t-1\t4\n");assertEquals(2,embed(2));}
    @Test void rejectsRepeatedSymbols() throws IOException {Files.writeString(x,"cell\ta\ta\nz\t2\t4\n");assertEquals(2,embed(2));}
    @Test void descendantAveragingAncestorExclusionAndMixing() throws IOException {
        assertEquals(0,bench("mean"),msg::toString);
        var rows=read("silhouettes.tsv");
        assertTrue(rows.get(1).startsWith("a\tfirst\tX\t2\t1.5\t6.5\t"));
        assertTrue(rows.get(2).startsWith("b\tchild\tX\t1\t1.0\t5.5\t"));
        assertTrue(rows.get(6).contains("\tNaN\tNaN\t"));
        String[] metrics=read("benchmark.tsv").get(1).split("\t");
        assertEquals("5",metrics[1]);assertEquals(1,Double.parseDouble(metrics[5]),1e-12);
        assertEquals(1,Double.parseDouble(metrics[6]),1e-12);
    }
    @Test void printedDenominator() throws IOException {
        assertEquals(0,bench("printed"));
        assertTrue(read("silhouettes.tsv").get(1).contains("\t1.5\t13.0\t"));
    }
    @Test void graphCycle() throws IOException {
        Files.writeString(tree,"child\tparent\na\tb\nb\ta\n");assertEquals(2,bench("mean"));
    }
    @Test void duplicateLabels() throws IOException {
        Files.writeString(labels,"a\tZ\tfirst\tA\n",StandardOpenOption.APPEND);assertEquals(2,bench("mean"));
    }
    @Test void differentMembership() throws IOException {
        Files.writeString(emb,"new\t1\n",StandardOpenOption.APPEND);assertEquals(2,bench("mean"));
    }
    @Test void outputIsNeverReused() throws IOException {
        assertEquals(0,bench("mean"));var first=read("benchmark.tsv");
        assertEquals(2,bench("printed"));assertEquals(first,read("benchmark.tsv"));
    }
}
