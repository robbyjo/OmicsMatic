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

final class DianaCliTest {
    @TempDir Path tmp;
    private Path a,b,out;
    private final ByteArrayOutputStream messages=new ByteArrayOutputStream();

    private Path image(String name,int w,int h,int... values) throws IOException {
        var img=new BufferedImage(w,h,BufferedImage.TYPE_USHORT_GRAY);
        for (int i=0;i<values.length;i++) img.getRaster().setSample(i%w,i/w,0,values[i]);
        Path p=tmp.resolve(name+".tif");
        assertTrue(ImageIO.write(img,"TIFF",p.toFile()));
        return p;
    }

    @BeforeEach void fixture() throws IOException {
        a=image("a",4,2,300,300,300,0,0,0,0,42);
        b=image("b",4,2,7,7,8,8,7,0,0,0);
        out=tmp.resolve("results");
    }

    private int run(String mode,String... options) {
        var args=new ArrayList<>(List.of("area","--a",a.toString(),"--b",b.toString(),"--out",out.toString(),"--mode",mode));
        args.addAll(List.of(options));
        var ps=new PrintStream(messages);
        return DianaCli.run(args.toArray(String[]::new),ps,ps);
    }

    private List<Map<String,String>> rows(String file) throws IOException {
        try (var t=AnalysisFileSupport.open(out.resolve(file+".tsv"))) {
            return t.getRecords().stream().map(row->row.toMap()).toList();
        }
    }

    private void failure(int code) throws IOException {
        String token=code==2?"FAIL2":"SKIP3";
        assertTrue(messages.toString().contains(token));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(token));
        assertFalse(Files.exists(out.resolve("overlap.tif")));
        assertFalse(Files.exists(out.resolve("pairs.tsv")));
        assertFalse(Files.exists(out.resolve("areas.tsv")));
    }

    @Test void pairPercentagesUseUnion() throws IOException {
        assertEquals(0,run("labels"),messages::toString);
        var pairs=rows("pairs");
        assertEquals(2,pairs.size());
        var first=pairs.get(0);
        assertEquals("300",first.get("label_a"));
        assertEquals("7",first.get("label_b"));
        assertEquals("2",first.get("overlap_pixels"));
        assertEquals(200.0/3,Double.parseDouble(first.get("percent_a")),1e-12);
        assertEquals(200.0/3,Double.parseDouble(first.get("percent_b")),1e-12);
        assertEquals(50,Double.parseDouble(first.get("percent_union")));
        assertEquals("1",pairs.get(1).get("overlap_pixels"));
        var objects=rows("objects");
        assertEquals("0",objects.get(0).get("partners"));
        assertEquals("2",objects.get(1).get("partners"));
    }

    @Test void areaCalibrationAndImage() throws IOException {
        assertEquals(0,run("labels","--pixel-size-um","0.5"));
        var data=rows("areas").get(0);
        assertEquals("um2",data.get("area_unit"));
        assertEquals("0.75",data.get("overlap_area"));
        assertEquals("0.25",data.get("a_only_area"));
        assertEquals("0.5",data.get("b_only_area"));
        var disk=ImageIO.read(out.resolve("overlap.tif").toFile());
        assertArrayEquals(new int[]{255,255,255,0,0,0,0,0},disk.getRaster().getSamples(0,0,4,2,0,(int[])null));
    }

    @Test void gatedTripleAndNegativeSelections() throws IOException {
        var gate=image("gate",4,2,1,0,1,0,0,0,0,1);
        assertEquals(0,run("labels","--gate",gate.toString(),"--normalizer",a.toString()));
        var data=rows("areas");
        assertEquals("0.75",data.get(0).get("overlap_ratio"));
        assertEquals("0.5",data.get(1).get("overlap_ratio"));
        assertEquals("1",data.get(1).get("a_only_pixels"));
        assertEquals("1",data.get(2).get("overlap_pixels"));
        assertEquals("0.25",data.get(2).get("overlap_ratio"));
    }

    @Test void diagonalObjectsAreConnectedAndBordersKept() throws IOException {
        a=image("x",4,2,255,0,0,255,0,255,0,0);
        b=image("y",4,2,0,0,0,0,0,1,0,0);
        assertEquals(0,run("binary"));
        assertEquals(3,rows("objects").size());
        var item=rows("pairs").get(0);
        assertEquals("2",item.get("a_pixels"));
        assertEquals(Math.sqrt(.5),Double.parseDouble(item.get("center_distance")),1e-12);
    }

    @Test void touchingBoundariesAloneAreDisjoint() throws IOException {
        a=image("x",2,1,1,0);
        b=image("y",2,1,0,1);
        assertEquals(0,run("binary"));
        assertTrue(rows("pairs").isEmpty());
        assertEquals("0",rows("areas").get(0).get("overlap_pixels"));
    }

    @Test void emptyMasksPreserveUndefinedRates() throws IOException {
        a=b=image("blank",4,2);
        assertEquals(0,run("binary","--normalizer",a.toString()));
        var data=rows("areas").get(0);
        for (String key:List.of("percent_union","percent_a","percent_b","overlap_ratio"))
            assertEquals("NA",data.get(key));
        assertTrue(messages.toString().contains("Empty normalizer"));
    }

    @Test void binaryRequiresOnePositiveValue() throws IOException {
        assertEquals(2,run("binary"));
        failure(2);
    }
    @Test void rejectRgbInput() throws IOException {
        assertTrue(ImageIO.write(new BufferedImage(4,2,BufferedImage.TYPE_INT_RGB),"TIFF",a.toFile()));
        assertEquals(2,run("labels"));
        failure(2);
    }
    @Test void missingInput() throws IOException {
        b=tmp.resolve("missing");
        assertEquals(3,run("labels"));
        failure(3);
    }
    @Test void differentGateGrid() throws IOException {
        assertEquals(2,run("labels","--gate",image("wrong",2,4).toString()));
        failure(2);
    }
    @Test void invalidCalibration() throws IOException {
        assertEquals(2,run("labels","--pixel-size-um","-1"));
        failure(2);
    }
    @Test void invalidPage() throws IOException {
        assertEquals(2,run("labels","--page","0"));
        failure(2);
    }
    @Test void preventOverflow() throws IOException {
        assertEquals(2,run("labels","--pixel-size-um","1e155"));
        failure(2);
    }
}
