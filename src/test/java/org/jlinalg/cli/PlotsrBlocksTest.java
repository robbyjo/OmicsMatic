/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.w3c.dom.Element;
import static org.junit.jupiter.api.Assertions.*;

class PlotsrBlocksTest {
    @TempDir Path dir;

    private Path write(String name,String text) throws IOException {
        Path file=dir.resolve(name); Files.writeString(file,text); return file;
    }
    private void inputs() throws IOException {
        write("a.len","1 400\n2 500\n");
        write("b.len","X 900\nY 1000\n");
        write("c.len","I 1800\nII 2000\n");
        write("genomes","a.len\tfirst\tft:cl\nb.len\tsecond\tft:cl\nc.len\tthird\tft:cl\n");
        write("one","1 0 100 X 0 200 SYN\n1 15 27 X 40 44 INV\n1 30 34 Y 20 36 TRANS\n2 10 100 Y 20 200 SYN\n");
        write("two","X 0 200 I 0 400 SYN\nX 40 44 I 80 92 INVDP\nY 20 200 II 40 400 SYN\n");
    }
    private int run(String stage,String dest,String... extra) {
        var args=new ArrayList<>(List.of(stage,"--genomes",dir.resolve("genomes").toString(),
            "--bp",dir.resolve("one").toString(),"--bp",dir.resolve("two").toString(),"--out",dir.resolve(dest).toString()));
        args.addAll(Arrays.asList(extra));
        return PlotsrCli.run(args.toArray(String[]::new),System.out,System.err);
    }
    private String table(String result,String name) throws IOException { return Files.readString(dir.resolve(result).resolve(name)); }

    @Test void bedpeUsesOneBasedStartsSignedSizeAndTranslocationFiltering() throws Exception {
        inputs();
        assertEquals(0,run("inspect","common","-s","10"));
        var blocks=table("common","blocks.tsv");
        assertTrue(blocks.contains("first\tsecond\t1\t1\t100\tX\t1\t200\tSYN"));
        assertTrue(blocks.contains("first\tsecond\t1\t16\t27\tX\t44\t41\tINV"));
        assertFalse(blocks.contains("\tTRANS\n"));
        assertTrue(blocks.contains("second\tthird\tX\t41\t44\tI\t92\t81\tINVDP"));
        assertEquals(0,run("inspect","trans","-s","10","--itx","--nodup"));
        assertTrue(table("trans","blocks.tsv").contains("\tTRANS\n"));
        assertFalse(table("trans","blocks.tsv").contains("INVDP"));
    }

    @Test void internalFocalGenomePropagatesToBothNeighborsWithTruncation() throws Exception {
        inputs();
        assertEquals(0,run("inspect","region","--reg","second:X:51-100","-s","1"));
        var rows=table("region","blocks.tsv").lines().toList();
        assertEquals(List.of("1\tfirst\tsecond\t1\t25\t49\tX\t51\t100\tSYN","2\tsecond\tthird\tX\t51\t100\tI\t101\t199\tSYN"),rows.subList(1,3));
        assertEquals(0,run("inspect","extended","--reg","second:X:51-100","--rtr","-s","1"));
        assertTrue(table("extended","blocks.tsv").contains("second\tthird\tX\t41\t44\tI\t92\t81\tINVDP"));
        assertEquals(2,run("inspect","emptyregion","--reg","second:X:401-450"));
        assertFalse(Files.exists(dir.resolve("emptyregion/blocks.tsv")));
        assertTrue(table("emptyregion","WARNINGS.md").contains("No overlapping SYN"));
    }

    @Test void chromosomeAnchorsAndNativePathsUseTheSameEndpoints() throws Exception {
        inputs();
        assertEquals(0,run("draw","figure","--chr","2"));
        var document=DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(dir.resolve("figure/plot.svg").toFile());
        var paths=document.getElementsByTagName("path");
        int bands=0; String firstCurve="";
        for(int i=0; i<paths.getLength(); i++) {
            var p=(Element)paths.item(i);
            if (!p.getAttribute("class").equals("block")) continue;
            bands++;
            if (bands==1) firstCurve=p.getAttribute("d");
        }
        assertEquals(2,bands);
        assertTrue(firstCurve.startsWith("M145.17,"), firstCurve);
        assertEquals(4,table("figure","homologs.tsv").lines().count());
        assertEquals(0,run("draw","vertical","--itx","-v","-s","1"));
        assertTrue(table("vertical","plot.svg").contains("data-ref=\"1\" data-query=\"Y\""));
        assertEquals(2,run("draw","vertical","-s","1"));
        assertTrue(Files.exists(dir.resolve("vertical/plot.svg")));
    }

    @Test void verticalPanelSpansTheCanvasAndLegendsReflectSelectedClasses() throws Exception {
        inputs();
        assertEquals(0,run("draw","wide","--itx","-v","--chr","2"));
        var doc=DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(dir.resolve("wide/plot.svg").toFile());
        var paths=doc.getElementsByTagName("path");
        var levels=new ArrayList<Double>();
        for (int i=0; i<paths.getLength(); i++) {
            var path=(Element)paths.item(i);
            if (path.getAttribute("class").equals("chromosome")) {
                String move=path.getAttribute("d");
                levels.add(Double.parseDouble(move.substring(1,move.indexOf(','))));
            }
        }
        assertEquals(3,levels.size());
        assertTrue(Collections.max(levels)-Collections.min(levels)>300);
        String text=doc.getDocumentElement().getTextContent();
        assertTrue(text.contains("Synteny"));
        assertFalse(text.contains("Duplication"));
        assertEquals(0,run("draw","horizontal"));
        var svg=table("horizontal","plot.svg");
        assertTrue(svg.contains("data-coordinates=\"11,100,21,200\" d=\"M145.17,"),svg);
    }

    @Test void compressedFastaAndMissingInputsHaveActionableResults() throws Exception {
        inputs();
        try(var out=new GZIPOutputStream(Files.newOutputStream(dir.resolve("gen.fa")))) {
            out.write((">1 human label\n"+"R".repeat(400)+"\n>2\n"+"n".repeat(500)+"\n").getBytes());
        }
        write("genomes","gen.fa\tfirst\nb.len\tsecond\tft:cl\nc.len\tthird\tft:cl\n");
        assertEquals(0,run("inspect","fasta"));
        Files.delete(dir.resolve("gen.fa"));
        assertEquals(3,run("inspect","missing"));
        assertTrue(table("missing","WARNINGS.md").contains("SKIP3"));
        assertFalse(Files.exists(dir.resolve("missing/blocks.tsv")));
    }

    @Test void preservesRibbonGroupingAndRejectsMixedInversionOrientation() throws Exception {
        inputs();
        Files.writeString(dir.resolve("one"),"1 110 130 X 215 260 SYN\n",StandardOpenOption.APPEND);
        assertEquals(0,run("inspect","ribbon","-R"));
        assertTrue(table("ribbon","blocks.tsv").contains("first\tsecond\t1\t1\t130\tX\t1\t260\tSYN"));
        Files.writeString(dir.resolve("one"),"1 50 70 X 150 110 INV\n",StandardOpenOption.APPEND);
        assertEquals(2,run("draw","mixed","-s","1"));
        assertTrue(table("mixed","WARNINGS.md").contains("Inconsistent query orientation"));
        assertFalse(Files.exists(dir.resolve("mixed/plot.svg")));
    }
}
