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

final class TissueTagCliTest {
    @TempDir Path dir;
    Path a,b,labels,spots,out;
    final ByteArrayOutputStream log=new ByteArrayOutputStream();

    Path image(String name,int w,int h,int bits) throws IOException {
        BufferedImage im=new BufferedImage(w,h,bits==8?BufferedImage.TYPE_BYTE_GRAY:BufferedImage.TYPE_USHORT_GRAY);
        for (int y=0;y<h;y++) for (int x=0;x<w;x++)
            im.getRaster().setSample(x,y,0,name.equals("b")?(y<50?2:5):(x<60?0:7));
        Path p=dir.resolve(name+".tif");
        assertTrue(ImageIO.write(im,"TIFF",p.toFile()));
        return p;
    }
    @BeforeEach void setup() throws IOException {
        a=image("a",120,120,8);
        b=image("b",120,120,8);
        labels=Files.writeString(dir.resolve("labels.tsv"),"level\tvalue\tlabel\n0\t0\tstart\n0\t7\tend\n1\t2\ttop\n1\t5\tbottom\n");
        spots=Files.writeString(dir.resolve("spots.tsv"),"spot\tx\ty\ns1\t30\t30\ns2\t160\t170\n");
        out=dir.resolve("results");
    }
    int run(String... more) {
        var args=new ArrayList<>(List.of("transfer","--level0",a.toString(),"--level1",b.toString(),
                "--labels",labels.toString(),"--spots",spots.toString(),"--ppm","1","--spot-ppm","2",
                "--median","paper","--out",out.toString()));
        args.addAll(List.of(more));
        var stream=new PrintStream(log);
        int rc=TissueTagCli.run(args.toArray(String[]::new),stream,stream);
        if (rc!=0) assertFalse(Files.exists(out.resolve("grid.tsv")));
        return rc;
    }
    List<Map<String,String>> read(String name) throws IOException {
        try (var rows=AnalysisFileSupport.open(out.resolve(name+".tsv"))) {
            return rows.getRecords().stream().map(x->x.toMap()).toList();
        }
    }
    @Test void staggeredGrid() throws IOException {
        assertEquals(0,run(),log.toString());
        var rows=read("grid");
        assertEquals(36,rows.size());
        assertEquals(15,Double.parseDouble(rows.get(0).get("y_um")));
        assertEquals(22.5,Double.parseDouble(rows.get(6).get("y_um")));
        assertEquals(15+15*Math.sqrt(3)/2,Double.parseDouble(rows.get(6).get("x_um")),1e-12);
    }
    @Test void transferAndAxis() throws IOException {
        assertEquals(0,run("--axis","1,2,5"),log.toString());
        var rows=read("spots");
        assertEquals("start",rows.get(0).get("label_0"));
        assertEquals("bottom",rows.get(1).get("label_1"));
        assertEquals(0,Double.parseDouble(rows.get(0).get("nearest_um")));
        assertEquals(-1,Double.parseDouble(rows.get(0).get("axis")));
        assertEquals(1,Double.parseDouble(rows.get(1).get("axis")));
    }
    @Test void exactDistances() throws IOException {
        assertEquals(0,run());
        var rows=read("grid");
        for (var p:rows) {
            double x=Double.parseDouble(p.get("x_um")),y=Double.parseDouble(p.get("y_um"));
            double d=rows.stream().filter(q->q.get("value_0").equals("7"))
                    .mapToDouble(q->Math.hypot(Double.parseDouble(q.get("x_um"))-x,Double.parseDouble(q.get("y_um"))-y))
                    .sorted().limit(10).average().orElseThrow();
            assertEquals(d,Double.parseDouble(p.get("distance_0_7_um")),1e-12);
        }
    }
    @Test void strictCutoff() throws IOException {
        Files.writeString(spots,"spot\tx\ty\nx\t30\t30\ny\t32\t30\n");
        assertEquals(0,run("--max-distance-um","1"));
        var row=read("spots").get(1);
        assertEquals("too_far",row.get("status"));
        assertEquals("",row.get("grid"));
        assertEquals("",row.get("label_0"));
    }
    @Test void tiesUseLowestIndex() throws IOException {
        Files.writeString(spots,"spot\tx\ty\nx\t30\t45\n");
        assertEquals(0,run());
        assertEquals("tie",read("spots").get(0).get("status"));
        assertEquals("0",read("spots").get(0).get("grid"));
    }
    @Test void backgroundDoesNotDefineDistances() throws IOException {
        assertEquals(0,run("--background","0"));
        assertEquals("background",read("spots").get(0).get("status"));
        assertFalse(read("grid").get(0).containsKey("distance_0_0_um"));
    }
    @Test void smallGroup() throws IOException {
        a=image("a",100,90,8);
        b=image("b",100,90,8);
        assertEquals(2,run());
        assertTrue(log.toString().contains("--small zeros"));
    }
    @Test void upstreamZerosRequireOptIn() throws IOException {
        a=image("a",100,90,8);
        b=image("b",100,90,8);
        assertEquals(0,run("--small","zeros"));
        assertTrue(log.toString().contains("placeholder"));
    }
    @Test void noUnknownCodes() throws IOException {
        Files.writeString(labels,"level\tvalue\tlabel\n0\t7\tend\n");
        assertEquals(2,run());
    }
    @Test void duplicateLegend() throws IOException {
        Files.writeString(labels,"1\t2\tother\n",StandardOpenOption.APPEND);
        assertEquals(2,run());
    }
    @Test void nonfinitePosition() throws IOException {
        Files.writeString(spots,"spot\tx\ty\nx\tNaN\t8\n");
        assertEquals(2,run());
    }
    @Test void duplicateSpots() throws IOException {
        Files.writeString(spots,"s2\t13\t27\n",StandardOpenOption.APPEND);
        assertEquals(2,run());
    }
    @Test void allDistant() throws IOException {
        Files.writeString(spots,"spot\tx\ty\ns1\t500\t1000\n");
        assertEquals(2,run("--max-distance-um","8"));
    }
    @Test void repeatedAnchor() { assertEquals(2,run("--axis","0,0,0")); }
    @Test void unknownAnchor() { assertEquals(2,run("--axis","0,3,7")); }
    @Test void wrongScale() { assertEquals(2,run("--max-distance-um","0")); }
    @Test void shapeMismatch() throws IOException { b=image("b",121,120,8); assertEquals(2,run()); }
    @Test void wrongDepth() throws IOException { b=image("b",120,120,16); assertEquals(2,run()); }
    @Test void missing() { b=dir.resolve("absent.tif"); assertEquals(3,run()); }
    @Test void twoRadii() throws IOException {
        assertEquals(1.875,TissueTagCli.radius(15,"paper"));
        assertEquals(7,TissueTagCli.radius(15,"package"));
        assertThrows(IOException.class,()->TissueTagCli.radius(2,"package"));
    }
    @Test void threeLandmarks() {
        assertEquals(-.5,TissueTagCli.axis(new double[]{0,10,10},new int[]{0,1,2}));
    }
}
