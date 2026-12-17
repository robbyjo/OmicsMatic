/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import javax.imageio.ImageTypeSpecifier;
import javax.imageio.IIOImage;
import javax.imageio.plugins.tiff.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class NanowellCliTest {
    @TempDir Path dir;
    BufferedImage green=gray(100,60),red=gray(100,60);
    String bounds="A\t0\t0\t100\t60\n";
    final ByteArrayOutputStream log=new ByteArrayOutputStream();

    static BufferedImage gray(int w,int h) {
        return new BufferedImage(w,h,BufferedImage.TYPE_USHORT_GRAY);
    }
    void box(BufferedImage img,int x,int y,int w,int h,int value) {
        for (int j=y;j<y+h;j++) for (int i=x;i<x+w;i++) img.getRaster().setSample(i,j,0,value);
    }
    void live() { box(green,10,10,16,16,60000); }
    void dead() { box(red,60,10,16,16,6000); }
    String save(BufferedImage img,String name) throws IOException {
        Path p=dir.resolve(name);
        assertTrue(ImageIO.write(img,"png",p.toFile()));
        return p.toString();
    }
    String review(String rows) throws IOException {
        return Files.writeString(dir.resolve("review.tsv"),"well_id\tlive\tdead\tother\n"+rows).toString();
    }
    int run(String... args) {
        var out=new PrintStream(log);
        return NanowellCli.run(args,out,out);
    }
    Path file(String name) { return dir.resolve("out").resolve(name); }
    int measure(String... options) throws IOException {
        String wells=Files.writeString(dir.resolve("in.tsv"),"well_id\tx\ty\twidth\theight\n"+bounds).toString();
        var cmd=new ArrayList<>(List.of("measure","--green",save(green,"g.png"),"--red",save(red,"r.png"),
                "--wells",wells,"--out",dir.resolve("out").toString()));
        cmd.addAll(List.of(options));
        return run(cmd.toArray(String[]::new));
    }
    void success(String... opts) throws IOException { assertEquals(0,measure(opts),log::toString); }
    void reject(String... opts) throws IOException {
        assertEquals(2,measure(opts),log::toString);
        assertTrue(Files.readString(file("WARNINGS.md")).contains("FAIL2"));
        assertFalse(Files.exists(file("wells.tsv")));
        assertFalse(Files.exists(file("overlay.png")));
    }
    List<String> values(String name,String key) throws IOException {
        try (var table=AnalysisFileSupport.open(file(name),key)) {
            return table.getRecords().stream().map(row -> row.get(key)).toList();
        }
    }
    String value(String key) throws IOException { return values("wells.tsv",key).get(0); }

    private int measureTiff(int tag,int value) throws IOException {
        live();
        Path path=dir.resolve("green.tif");
        var writer=ImageIO.getImageWritersByFormatName("TIFF").next();
        try (var stream=ImageIO.createImageOutputStream(path.toFile())) {
            writer.setOutput(stream);
            var type=ImageTypeSpecifier.createFromRenderedImage(green);
            var meta=TIFFDirectory.createFromMetadata(writer.getDefaultImageMetadata(type,writer.getDefaultWriteParam()));
            if (tag>0) meta.addTIFFField(new TIFFField(BaselineTIFFTagSet.getInstance().getTag(tag),value));
            writer.write(null,new IIOImage(green,null,meta.getAsMetadata()),null);
        } finally { writer.dispose(); }
        if (tag>0) try (var in=ImageIO.createImageInputStream(path.toFile())) {
            var reader=ImageIO.getImageReaders(in).next();
            try {
                reader.setInput(in);
                var tags=TIFFDirectory.createFromMetadata(reader.getImageMetadata(0));
                assertEquals(value,tags.getTIFFField(tag).getAsInt(0),"Fixture must preserve the explicit TIFF tag");
            } finally { reader.dispose(); }
        }
        String wells=Files.writeString(dir.resolve("wells.tsv"),"well_id\tx\ty\twidth\theight\n"+bounds).toString();
        return run("measure","--green",path.toString(),"--red",save(red,"red.png"),
                "--wells",wells,"--out",dir.resolve("out").toString());
    }
    @Test void normalTiffKeepsUnsignedMeasurements() throws IOException {
        assertEquals(0,measureTiff(0,0),log::toString);
        assertEquals("live",value("state"));
        assertEquals("60000",value("green_max"));
        assertEquals(List.of("60000"),values("objects.tsv","peak"));
    }
    private void invalidTiff(int tag,int value) throws IOException {
        assertEquals(2,measureTiff(tag,value),log::toString);
        String warning=Files.readString(file("WARNINGS.md"));
        assertTrue(warning.contains("FAIL2") && warning.contains("top-left BlackIsZero"));
        assertFalse(Files.exists(file("wells.tsv")));
        assertFalse(Files.exists(file("objects.tsv")));
        assertFalse(Files.exists(file("overlay.png")));
    }
    @Test void whiteIsZeroTiffRejectedBeforeInversion() throws IOException { invalidTiff(262,0); }
    @Test void nonTopLeftTiffRejectedBeforeCoordinatesAreApplied() throws IOException { invalidTiff(274,4); }
    @Test void help() { assertEquals(0,run("--help")); }
    @Test void wrongMode() { assertEquals(2,run("acquire")); }
    @Test void missingImage() {
        assertEquals(3,run("measure","--green",dir.resolve("none").toString(),"--out",dir.resolve("out").toString()));
        assertTrue(log.toString().contains("SKIP3"));
    }
    @Test void empty() throws IOException {
        success();
        assertEquals("empty",value("occupancy"));
        assertEquals("NA",value("red_threshold"));
        assertTrue(log.toString().contains("both intensity"));
    }
    @Test void singleLive() throws IOException {
        live();
        success();
        assertEquals("single",value("occupancy"));
        assertEquals("live",value("state"));
        assertEquals("30000",value("green_threshold"));
        assertEquals(List.of("60000"),values("objects.tsv","peak"));
        assertEquals(List.of("17.5"),values("objects.tsv","centroid_x"));
        assertEquals(100,ImageIO.read(file("overlay.png").toFile()).getWidth());
    }
    @Test void redOnly() throws IOException {
        dead();
        success();
        assertEquals("dead",value("state"));
    }
    @Test void overlapIsOneGroup() throws IOException {
        live();
        box(red,12,12,16,16,180);
        success();
        assertEquals("dead",value("state"));
        assertEquals("single",value("occupancy"));
        assertEquals(List.of("1","1"),values("objects.tsv","group_id"));
        assertTrue(value("flags").contains("dual_positive"));
    }
    @Test void mixed() throws IOException {
        live(); dead(); success();
        assertEquals("mixed",value("state"));
        assertEquals("doublet",value("occupancy"));
    }
    @Test void triple() throws IOException {
        live(); dead();
        box(green,36,10,16,16,60000);
        success();
        assertEquals("multiplet",value("occupancy"));
    }
    @Test void localRangePerWell() throws IOException {
        bounds="A\t0\t0\t50\t60\nB\t50\t0\t50\t60\n";
        live();
        box(green,60,10,16,16,1025);
        success();
        assertEquals(List.of("30000","513"),values("wells.tsv","green_threshold"));
        assertEquals(List.of("single","single"),values("wells.tsv","occupancy"));
    }
    @Test void subthreshold() throws IOException {
        box(green,10,10,16,16,1023);
        box(red,50,10,16,16,127);
        success();
        assertEquals("empty",value("occupancy"));
    }
    @Test void inclusiveThreshold() throws IOException {
        box(green,10,10,15,10,1024);
        box(red,50,10,10,15,128);
        success();
        assertEquals("doublet",value("occupancy"));
    }
    @Test void speck() throws IOException {
        box(green,10,10,10,14,1500);
        success();
        assertEquals("1",value("below_area"));
        assertEquals("empty",value("occupancy"));
    }
    @Test void crowded() throws IOException {
        live();
        box(red,27,10,16,16,4000);
        success();
        assertEquals("unresolved",value("occupancy"));
        assertEquals("1",value("other"));
        assertTrue(value("flags").contains("nearby"));
        assertFalse(value("flags").contains("dual_positive"));
    }
    @Test void separationInclusive() throws IOException {
        live();
        box(red,30,10,16,16,4000);
        success();
        assertEquals("doublet",value("occupancy"));
    }
    @Test void clipped() throws IOException {
        box(green,0,5,16,16,1300);
        success();
        assertTrue(value("flags").contains("clipped"));
        assertEquals("unresolved",value("state"));
    }
    @Test void elongated() throws IOException {
        box(green,4,5,20,10,1300);
        success();
        assertTrue(value("flags").contains("elongated"));
    }
    @Test void oversized() throws IOException {
        box(red,10,10,40,40,300);
        success();
        assertEquals("unresolved",value("state"));
        assertTrue(value("flags").contains("large"));
    }
    @Test void sparse() throws IOException {
        box(green,5,5,14,14,1500);
        box(green,19,19,14,14,1500);
        success();
        assertEquals(1,values("objects.tsv","area_px").size());
        assertTrue(value("flags").contains("sparse"));
    }
    @Test void reviewKeepsAuto() throws IOException {
        live();
        success("--review",review("A\t0\t2\t0\n"));
        assertEquals("single",value("auto_occupancy"));
        assertEquals("doublet",value("occupancy"));
        assertEquals("dead",value("state"));
        assertEquals("1",value("reviewed"));
    }
    @Test void absolute8() throws IOException {
        green=new BufferedImage(100,60,BufferedImage.TYPE_BYTE_GRAY);
        red=new BufferedImage(100,60,BufferedImage.TYPE_BYTE_GRAY);
        box(green,10,20,16,16,200);
        success("--profile","absolute","--green-threshold","200","--red-threshold","255");
        assertEquals("live",value("state"));
    }
    @Test void missingReview() throws IOException {
        assertEquals(3,measure("--review",dir.resolve("none").toString()));
        assertFalse(Files.exists(file("objects.tsv")));
    }
    @Test void unrecognizedReview() throws IOException { reject("--review",review("Z\t0\t2\t0\n")); }
    @Test void duplicateReview() throws IOException { reject("--review",review("A\t0\t2\t0\nA\t1\t0\t0\n")); }
    @Test void negativeReview() throws IOException { reject("--review",review("A\t0\t-1\t0\n")); }
    @Test void overlap() throws IOException { bounds+="B\t2\t3\t6\t7\n"; reject(); }
    @Test void outOfBounds() throws IOException { bounds="A\t1\t0\t100\t60\n"; reject(); }
    @Test void noRegions() throws IOException { bounds=""; reject(); }
    @Test void duplicateId() throws IOException { bounds="A\t0\t0\t10\t5\nA\t0\t6\t10\t5\n"; reject(); }
    @Test void badMaskSize() throws IOException { red=gray(99,60); reject(); }
    @Test void rgbChannels() throws IOException { red=new BufferedImage(100,60,BufferedImage.TYPE_INT_RGB); reject(); }
    @Test void badThreshold() throws IOException { reject("--green-threshold","200"); }
    @Test void badArea() throws IOException { reject("--min-area","500","--max-area","400"); }
    @Test void badDistance() throws IOException { reject("--min-distance","-1"); }
    @Test void noOverwrite() throws IOException {
        live(); success();
        assertEquals(2,measure());
        assertEquals("live",value("state"));
    }
}
