/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.VasometricsCli.*;

final class VasometricsCliTest {
    @TempDir Path folder;
    final ByteArrayOutputStream output=new ByteArrayOutputStream();

    private int call(String... argv) {
        var s=new PrintStream(output);
        return VasometricsCli.run(argv,s,s);
    }
    private int profile(String body) throws IOException {
        Path p=Files.writeString(folder.resolve("in.tsv"),"frame\tline\tsamples\n"+body);
        return call("profiles","--input",p.toString(),"--pixel-width","0.5",
                "--out",folder.resolve("out").toString());
    }

    @Test void help() { assertEquals(0,call("--help")); }
    @Test void unknown() { assertEquals(2,call("auto")); }
    @Test void scale() throws IOException {
        var w=width(new double[]{0,0,1,3,1,0,0},2);
        assertEquals(3,w.raw(),1e-12);
        assertEquals(.5,w.threshold());
    }
    @Test void flat() throws IOException {
        var w=width(new double[]{20,20,20,20},1);
        assertEquals("constant",w.status());
        assertTrue(Double.isNaN(w.raw()));
    }
    @Test void endpoint() throws IOException {
        var w=width(new double[]{0,1,3,4,1,0,100},1);
        assertEquals(.02,w.threshold(),1e-12);
        assertEquals("low_threshold",w.status());
    }
    @Test void repeatedPeak() throws IOException {
        var w=width(new double[]{0,4,0,0,4,0,0},1);
        assertEquals(4,w.intersections());
        assertEquals(4,w.raw());
    }
    @Test void exactHitTwice() throws IOException {
        var w=width(new double[]{0,1,4,8,4,1,0},1);
        assertEquals(4,w.intersections());
        assertEquals(2,w.raw());
    }
    @Test void missingHalf() throws IOException {
        assertEquals("too_few_crossings",width(new double[]{0,1,2,3,4},1).status());
    }
    @Test void shortProfile() { assertThrows(IOException.class,()->width(new double[]{0,2,1},1)); }
    @Test void badNumber() { assertThrows(IOException.class,()->width(new double[]{1,Double.NaN,3,2},1)); }
    @Test void badLength() throws IOException {
        assertEquals(2,profile("1\tfirst\t0,1,2,1,0,0\n1\tsecond\t0,1,2,1,0\n"));
        assertFalse(Files.exists(folder.resolve("out/diameters.tsv")));
    }
    @Test void duplicate() throws IOException {assertEquals(2,profile("1\tA\t0,2,0,0\n1\tA\t0,3,0,0\n"));}
    @Test void frameMismatch() throws IOException {assertEquals(2,profile("1\tA\t0,2,0,0\n2\tB\t0,3,0,0\n"));}
    @Test void frameOrder() throws IOException {assertEquals(2,profile("2\tA\t0,2,0,0\n1\tA\t0,3,0,0\n"));}
    @Test void noFile() {
        assertEquals(3,call("profiles","--input",folder.resolve("x").toString(),"--out",folder.resolve("out").toString(),"--pixel-width","1"));
        assertTrue(output.toString().contains("SKIP3"));
    }
    @Test void scaleZero() {
        assertEquals(2,call("profiles","--input",folder.resolve("x").toString(),"--out",folder.resolve("out").toString(),"--pixel-width","0"));
    }
    @Test void summary() throws IOException {
        assertEquals(0,profile("1\ta\t0,0,4,4,0,0\n1\tb\t0,0,0,0,0,0\n1\tc\t0,4,4,4,0,0\n"));
        try (var parser=AnalysisFileSupport.open(folder.resolve("out/frames.tsv"),"mean","sd")) {
            var row=parser.getRecords().get(0);
            assertEquals("2",row.get("non_nan"));
            assertEquals(1.25,Double.parseDouble(row.get("mean")));
            assertEquals(Math.sqrt(.125),Double.parseDouble(row.get("sd")),1e-12);
        }
    }
    @Test void allUndefined() throws IOException {
        assertEquals(0,profile("1\ta\t0,0,0,0\n"));
        assertTrue(Files.readString(folder.resolve("out/frames.tsv")).contains("NaN"));
        assertTrue(output.toString().contains("flagged"));
    }
    @Test void horizontal() throws IOException {
        var lines=place(List.of(new Point(1,7),new Point(15,7)),8,4);
        assertEquals(4,lines.size());
        assertEquals(new Point(2,11),lines.get(0).from());
        assertEquals(new Point(14,3),lines.get(3).to());
    }
    @Test void vertical() throws IOException {
        var lines=place(List.of(new Point(7,1),new Point(7,15)),8,4);
        assertEquals(new Point(11,2),lines.get(0).from());
        assertEquals(new Point(3,14),lines.get(3).to());
    }
    @Test void shortFirstSegment() {
        assertThrows(IOException.class,()->place(List.of(new Point(1,1),new Point(1,2),new Point(1,10)),8,5));
    }
    @Test void badVertices() {
        assertThrows(IOException.class,()->place(List.of(new Point(1,1),new Point(1,1)),8,1));
    }
    @Test void bilinear() throws IOException {
        var r=new BufferedImage(6,6,BufferedImage.TYPE_USHORT_GRAY).getRaster();
        r.setSample(1,2,0,2048);
        var v=sample(r,new Line("A",new Point(.5,1.5),new Point(4.5,1.5),4));
        assertArrayEquals(new double[]{512,512,0,0,0},v);
    }
    @Test void outside() {
        var r=new BufferedImage(6,6,BufferedImage.TYPE_BYTE_GRAY).getRaster();
        assertThrows(IOException.class,()->sample(r,new Line("A",new Point(0,0),new Point(6,0),6)));
    }
    @Test void fixedGeometry() throws IOException {
        var lines=Files.writeString(folder.resolve("x.tsv"),"line\tx1\ty1\tx2\ty2\nA\t0\t2\t6\t2\n");
        var image=new BufferedImage(7,5,BufferedImage.TYPE_BYTE_GRAY);
        for (int i=2;i<=4;i++) image.getRaster().setSample(i,2,0,219);
        Path tiff=folder.resolve("frame.tif");
        assertTrue(ImageIO.write(image,"TIFF",tiff.toFile()));
        assertEquals(0,call("image","--input",tiff.toString(),"--lines",lines.toString(),"--pixel-width","2",
                "--out",folder.resolve("out").toString()),output.toString());
        try (var parser=AnalysisFileSupport.open(folder.resolve("out/diameters.tsv"),"diameter")) {
            assertEquals(6,Double.parseDouble(parser.getRecords().get(0).get("diameter")));
        }
    }
}
