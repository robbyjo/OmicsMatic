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

final class TrapHistoCliTest {
    @TempDir Path dir;
    final ByteArrayOutputStream log=new ByteArrayOutputStream();
    final BufferedImage section=new BufferedImage(22,20,BufferedImage.TYPE_INT_RGB);
    static final int BLUE=0x0000ff, RED=0xff0000, WHITE=0xffffff;
    @BeforeEach void base() {
        box(0,0,22,20,WHITE);
        box(6,6,10,8,BLUE);
        box(8,4,4,2,RED);
    }
    void box(int x,int y,int w,int h,int color) {
        for (int j=y;j<y+h;j++) for (int i=x;i<x+w;i++) section.setRGB(i,j,color);
    }
    Path out(String name) { return dir.resolve("result").resolve(name); }
    int run(String... args) {
        var stream=new PrintStream(log);
        return TrapHistoCli.run(args,stream,stream);
    }
    int measure(String region,String coords,String scale,String... args) throws IOException {
        Path image=dir.resolve("section.png");
        ImageIO.write(section,"png",image.toFile());
        var opts=new ArrayList<>(List.of("measure","--image",image.toString(),"--um-per-pixel",scale,
                region,coords,"--out",dir.resolve("result").toString()));
        opts.addAll(List.of(args));
        return run(opts.toArray(String[]::new));
    }
    int roi(String... args) throws IOException { return measure("--roi","0,0,22,20","2",args); }
    void success(String... args) throws IOException { assertEquals(0,roi(args),log::toString); }
    double n(String key) throws IOException {
        try (var t=AnalysisFileSupport.open(out("measurements.tsv"),key)) {
            return Double.parseDouble(t.getRecords().get(0).get(key));
        }
    }
    void reject(String... args) throws IOException {
        assertEquals(2,roi(args));
        assertTrue(log.toString().contains("FAIL2"));
        assertFalse(Files.exists(out("measurements.tsv")));
        assertFalse(Files.exists(out("overlay.png")));
    }
    String save(BufferedImage b,String file) throws IOException {
        Path p=dir.resolve(file);
        ImageIO.write(b,"png",p.toFile());
        return p.toString();
    }

    @Test void help() { assertEquals(0,run("--help")); }
    @Test void action() { assertEquals(2,run("solve")); }
    @Test void missingImage() {
        assertEquals(3,run("measure","--image",dir.resolve("absent").toString(),"--um-per-pixel","1",
                "--roi","0,0,1,1","--out",dir.resolve("result").toString()));
        assertTrue(log.toString().contains("SKIP3"));
    }
    @Test void physicalUnits() throws IOException {
        success();
        assertEquals(440,n("roi_px"));
        assertEquals(80,n("bone_px"));
        assertEquals(36,n("BS_faces"));
        assertEquals(4,n("OcS_faces"));
        assertEquals(8,n("oc_px"));
        assertEquals(.072,n("BS_mm"),1e-12);
        assertEquals(1/.072,n("OcN_per_BS_mm"),1e-12);
        assertEquals(100.0/9,n("OcS_per_BS_pct"),1e-12);
        assertTrue(Files.size(out("overlay.png"))>0);
    }
    @Test void platePreset() throws IOException {
        assertEquals(0,measure("--r016","2,0","50"),log::toString);
        assertEquals(225,n("roi_px"));
        assertEquals(.5625,n("tissue_mm2"),1e-12);
        var m=ImageIO.read(out("roi.png").toFile());
        assertEquals(0xffffff,m.getRGB(2,5)&0xffffff);
        assertEquals(0,m.getRGB(2,4)&0xffffff);
        assertEquals(0,m.getRGB(17,6)&0xffffff);
    }
    @Test void borderNotSurface() throws IOException {
        assertEquals(0,measure("--roi","6,2,10,16","2"));
        assertEquals(20,n("BS_faces"));
    }
    @Test void arbitraryROI() throws IOException {
        var mask=new BufferedImage(22,20,BufferedImage.TYPE_INT_RGB);
        for (int y=0;y<20;y++) for (int x=0;x<22;x++) if (x<15 && (x!=0 || y!=0)) mask.setRGB(x,y,WHITE);
        assertEquals(0,measure("--roi-mask",save(mask,"mask.png"),"2","--min-pixels","1"));
        assertEquals(299,n("roi_px"));
        assertEquals(72,n("bone_px"));
    }
    @Test void circularHue() throws IOException {
        box(8,4,4,2,0xff0020);
        success("--trap","345,15,99,100,99,100");
        assertEquals(1,n("OcN"));
    }
    @Test void weakRegionRequiresConnectedSeed() throws IOException {
        box(2,1,2,2,0x90a0d0);
        box(5,7,1,4,0x90a0d0);
        success("--bone-seed","90");
        assertEquals(84,n("bone_px"));
    }
    @Test void reconstructionPreservesContour() throws IOException {
        box(2,1,1,3,BLUE);
        box(5,9,1,2,BLUE);
        success("--erode-bone","1");
        assertEquals(82,n("bone_px"));
    }
    @Test void closeCrack() throws IOException {
        box(12,6,1,8,WHITE);
        success("--close-bone","1");
        assertEquals(80,n("bone_px"));
    }
    @Test void fillHoles() throws IOException {
        box(10,9,3,3,WHITE);
        success("--fill-holes","1");
        assertEquals(80,n("bone_px"));
    }
    @Test void openChannelsAreNotHoles() throws IOException {
        box(10,6,1,5,WHITE);
        success("--fill-holes","1");
        assertEquals(75,n("bone_px"));
    }
    @Test void mergeFragmentsBeforeSize() throws IOException {
        box(10,4,1,2,WHITE);
        success("--merge","1","--min-pixels","8");
        assertEquals(8,n("oc_px"));
        assertEquals(1,n("OcN"));
    }
    @Test void diagonalObjectsConnected() throws IOException {
        box(12,3,1,1,RED);
        success();
        assertEquals(1,n("OcN"));
        assertEquals(9,n("oc_px"));
    }
    @Test void distantSignalExcluded() throws IOException {
        box(8,1,4,2,RED);
        success();
        assertEquals(8,n("oc_px"));
    }
    @Test void overlapIsNotDoubleCounted() throws IOException {
        box(10,4,1,2,WHITE);
        success("--gap-px","1");
        assertEquals(2,n("OcN"));
        assertEquals(6,n("OcS_faces"));
    }
    @Test void noEventsWarn() throws IOException {
        success("--min-pixels","9");
        assertEquals(0,n("OcN"));
        assertEquals(0,n("OcS_per_BS_pct"));
        assertTrue(log.toString().contains("No qualifying"));
    }
    @Test void missingReviewedMask() throws IOException {
        String missing=dir.resolve("none").toString();
        assertEquals(3,roi("--bone-mask",missing,"--trap-mask",missing));
    }
    @Test void maskSize() throws IOException {
        assertEquals(2,measure("--roi-mask",save(new BufferedImage(1,2,1),"wrong.png"),"2"));
    }
    @Test void malformedImage() throws IOException {
        Path f=Files.writeString(dir.resolve("x.png"),"invalid");
        assertEquals(2,run("measure","--image",f.toString(),"--um-per-pixel","1","--roi","0,0,1,1","--out",dir.resolve("result").toString()));
    }
    @Test void noInternalInterface() throws IOException {
        box(0,0,22,20,BLUE);
        reject();
    }
    @Test void missingSecondMask() throws IOException { reject("--trap-mask","x.png"); }
    @Test void overlappingStains() throws IOException { reject("--trap","180,260,20,100,10,100"); }
    @Test void duplicateRoiChoice() throws IOException { reject("--r016","0,0"); }
    @Test void badRegion() throws IOException { assertEquals(2,measure("--roi","1,1,22,20","2")); }
    @Test void badScale() throws IOException { assertEquals(2,measure("--roi","0,0,22,20","0")); }
    @Test void invalidThresholds() throws IOException { reject("--bone","0,380,0,50,0,90"); }
    @Test void invalidSeed() throws IOException { reject("--bone-seed","1"); }
    @Test void invalidBinary() throws IOException { reject("--fill-holes","2"); }
    @Test void refuseOverwrite() throws IOException {
        success();
        assertEquals(2,roi());
        assertEquals(4,n("OcS_faces"));
    }
}
