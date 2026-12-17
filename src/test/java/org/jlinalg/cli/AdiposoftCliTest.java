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

final class AdiposoftCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream bytes=new ByteArrayOutputStream();
    private static final String HEADER="replicate\tsection\timage\tfile\tpixel_size\n";
    private static final String RECORD="R1\tA\tfield1\tone.tif\t0.5\n";

    private int run(String... args) {
        var stream=new PrintStream(bytes);
        return AdiposoftCli.run(args,stream,stream);
    }

    private int labels(String rows,String unit) throws Exception {
        var p=Files.writeString(dir.resolve("list.tsv"),HEADER+rows);
        return run("labels","--images",p.toString(),"--units",unit,"--out",dir.resolve("out").toString());
    }

    private int segment(String low,String high,String edges,Path plugin) throws IOException {
        var p=Files.writeString(dir.resolve("list.tsv"),HEADER+RECORD);
        return run("segment","--images",p.toString(),"--units","um","--min-diameter",low,
                "--max-diameter",high,"--edges",edges,"--plugin",plugin.toString(),
                "--imagej",plugin.toString(),"--out",dir.resolve("out").toString());
    }

    private Path mask(String name,int... values) throws Exception {
        BufferedImage b=new BufferedImage(values.length,1,BufferedImage.TYPE_USHORT_GRAY);
        for (int i=0;i<values.length;i++) b.getRaster().setSample(i,0,0,values[i]);
        Path p=dir.resolve(name);
        assertTrue(ImageIO.write(b,"TIFF",p.toFile()));
        return p;
    }

    @Test void help(){assertEquals(0,run("--help"));assertTrue(bytes.toString().contains("SKIP3"));}
    @Test void badAction(){assertEquals(2,run("image"));}
    @Test void labelsRejectFilters(){assertEquals(2,run("labels","--edges","exclude"));}
    @Test void invalidUnits() throws Exception {assertEquals(2,labels(RECORD,"mm"));}
    @Test void pixelNeedsOne() throws Exception {assertEquals(2,labels(RECORD,"pixel"));}
    @Test void incompleteList() throws Exception {assertEquals(2,labels("R1\tA\tfield1\n","um"));}
    @Test void invalidScale(){
        for (String x:List.of("0","-1","1e300","NaN","Infinity","1e-280"))
            assertThrows(IOException.class,()->AdiposoftCli.magnitude(x,"scale"));
    }
    @Test void exactConvention() throws Exception {
        assertEquals(2,AdiposoftCli.diameter(3.1416),1e-15);
        assertNotEquals(2,AdiposoftCli.diameter(Math.PI));
        assertThrows(IOException.class,()->AdiposoftCli.diameter(0));
    }
    @Test void missing() throws Exception {
        assertEquals(3,labels(RECORD,"um"));assertTrue(bytes.toString().contains("SKIP3"));
        assertFalse(Files.exists(dir.resolve("out/objects.tsv")));
    }
    @Test void missingRuntime() throws Exception {assertEquals(3,segment("5","100","keep",dir.resolve("absent")));}
    @Test void swappedLimits() throws Exception {assertEquals(2,segment("100","5","keep",dir.resolve("absent")));}
    @Test void invalidEdges() throws Exception {assertEquals(2,segment("5","100","false",dir.resolve("absent")));}
    @Test void wrongPlugin() throws Exception {
        assertEquals(2,segment("5","100","exclude",Files.writeString(dir.resolve("wrong.jar"),"wrong")));
        assertTrue(bytes.toString().contains("checksum"));
    }
    @Test void blankImage() throws Exception {
        mask("one.tif",0,0,0);
        assertEquals(2,labels(RECORD,"um"));
        assertTrue(bytes.toString().contains("No objects"));
        assertFalse(Files.exists(dir.resolve("out/objects.tsv")));
    }
    @Test void rgbLabelsRejected() throws Exception {
        ImageIO.write(new BufferedImage(2,2,BufferedImage.TYPE_INT_RGB),"TIFF",dir.resolve("one.tif").toFile());
        assertEquals(2,labels(RECORD,"um"));
    }
    @Test void repeatedPath() throws Exception {
        mask("one.tif",3,4);
        assertEquals(2,labels(RECORD+RECORD.replace("field1","field2"),"um"));
    }
    @Test void repeatedID() throws Exception {
        mask("one.tif",3,4);mask("two.tif",3);
        assertEquals(2,labels(RECORD+RECORD.replace("one","two"),"um"));
    }
    @Test void reviewedIDsAndScale() throws Exception {
        mask("one.tif",65535,0,2,65535);
        assertEquals(0,labels(RECORD,"um"),bytes.toString());
        try(var tab=AnalysisFileSupport.open(dir.resolve("out/objects.tsv"),"object","area","D-eq")) {
            var rows=tab.getRecords();
            assertEquals(2,rows.size());assertEquals("65535",rows.get(1).get("object"));
            assertEquals(0.5,Double.parseDouble(rows.get(1).get("area")));
            assertEquals(0.25,Double.parseDouble(rows.get(0).get("area")));
        }
    }
    @Test void groupingAndMissingImages() throws Exception {
        mask("one.tif",1,2);mask("two.tif",5,5,5,5);mask("three.tif",0);mask("four.tif",1);
        String data=RECORD+"R1\tA\tf2\ttwo.tif\t0.5\nR1\tA\tf3\tthree.tif\t0.5\nR2\tA\tf4\tfour.tif\t1\n";
        assertEquals(0,labels(data,"um"),bytes.toString());
        assertTrue(bytes.toString().contains("Images with no objects: 1"));
        try(var tab=AnalysisFileSupport.open(dir.resolve("out/sections.tsv"),"replicate","section","count")) {
            var rows=tab.getRecords();
            assertEquals(2,rows.size());var a=rows.get(0);
            assertEquals("3",a.get("images"));assertEquals("2",a.get("with_objects"));
            assertEquals("3",a.get("count"));
            assertEquals(0.5,Double.parseDouble(a.get("pooled_mean_area")));
            assertEquals(0.625,Double.parseDouble(a.get("image_mean_area")));
        }
    }
}
