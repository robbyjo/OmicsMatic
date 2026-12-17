/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class MesmerMasksCliTest {
    @TempDir Path dir;
    final ByteArrayOutputStream log=new ByteArrayOutputStream();
    final MesmerMasksCli.Grid grid=new MesmerMasksCli.Grid(11,11);
    final float[] peaks=new float[121],inside=new float[121];

    int run(String... args) {
        var s=new PrintStream(log);
        return MesmerMasksCli.run(args,s,s);
    }
    int[] mask() { return grid.segment(peaks,inside,.1,.2,0,0,0); }
    void box(int x,int y,int w,int h,float v) {
        for (int r=y;r<y+h;r++) Arrays.fill(inside,r*11+x,r*11+x+w,v);
    }
    static int sum(int[] mask) { return Arrays.stream(mask).sum(); }

    @Test void help() { assertEquals(0,run("--help")); }
    @Test void operation() { assertEquals(2,run("predict")); }
    @Test void unknownArgument() { assertEquals(2,run("segment","--blah","1")); }
    @Test void missingFile() {
        assertEquals(3,run("segment","--input",dir.resolve("absent.tiff").toString(),"--out",dir.resolve("out").toString()));
        assertTrue(log.toString().contains("SKIP3"));
    }
    @Test void malformed() throws IOException {
        var p=Files.writeString(dir.resolve("bad.tiff"),"not an image");
        assertEquals(2,run("segment","--input",p.toString(),"--out",dir.resolve("out").toString()));
        assertFalse(Files.exists(dir.resolve("out/whole-cell.tiff")));
    }
    @Test void noMarkers() {
        Arrays.fill(inside,1);
        assertEquals(0,sum(mask()));
    }
    @Test void constantMaxima() {
        Arrays.fill(inside,1);
        Arrays.fill(peaks,1);
        assertEquals(0,sum(mask()));
    }
    @Test void heights() {
        peaks[60]=.085f;
        Arrays.fill(inside,1);
        assertEquals(121,sum(grid.segment(peaks,inside,.075,.2,0,15,15)));
        assertEquals(0,sum(grid.segment(peaks,inside,.1,.2,0,15,15)));
    }
    @Test void markerOutsideMask() {
        peaks[0]=1;
        box(1,1,9,9,1);
        assertEquals(0,sum(mask()));
    }
    @Test void thresholdIsStrict() {
        peaks[60]=1;
        Arrays.fill(inside,.2f);
        assertEquals(0,sum(mask()));
    }
    @Test void floodUsesFourNeighbors() {
        peaks[60]=1;
        inside[60]=inside[72]=1;
        assertEquals(1,sum(mask()));
    }
    @Test void plateauUsesEightNeighbors() {
        Arrays.fill(inside,1);
        peaks[60]=peaks[72]=1;
        assertEquals(121,sum(mask()));
    }
    @Test void radiusTwoSuppression() {
        peaks[60]=.9f;
        peaks[62]=.85f;
        var p=grid.peaks(peaks,.1f);
        assertTrue(p[60]);
        assertFalse(p[62]);
    }
    @Test void separatedMaxima() {
        peaks[58]=peaks[62]=1;
        Arrays.fill(inside,1);
        var result=mask();
        assertEquals(1,result[58]);
        assertEquals(2,result[62]);
        assertEquals(1,result[60]);
    }
    @Test void removeAndRenumber() {
        peaks[0]=peaks[60]=1;
        inside[0]=1;
        box(3,3,5,3,1);
        assertEquals(15,sum(grid.segment(peaks,inside,.1,.2,0,15,15)));
    }
    @Test void removeBelowArea() {
        peaks[60]=1;
        box(3,3,5,3,1);
        assertEquals(0,sum(grid.segment(peaks,inside,.1,.2,0,16,0)));
    }
    @Test void fillOnlyBelowLimit() {
        box(1,1,9,9,1);
        box(4,4,2,2,0);
        peaks[24]=1;
        assertEquals(77,sum(grid.segment(peaks,inside,.1,.2,0,0,4)));
        assertEquals(81,sum(grid.segment(peaks,inside,.1,.2,0,0,5)));
    }
    @Test void openNotch() {
        box(1,1,9,9,1);
        inside[12]=0;
        peaks[60]=1;
        assertEquals(80,sum(grid.segment(peaks,inside,.1,.2,0,0,15)));
    }
    @Test void reflectedEdges() {
        Arrays.fill(inside,.7f);
        assertArrayEquals(inside,grid.gaussian(inside,2),1e-7f);
    }
    @Test void normalizedKernel() {
        inside[0]=1;
        float[] r=grid.gaussian(inside,2);
        double sum=0;
        for (float v:r) sum+=v;
        assertEquals(1,sum,1e-6);
        assertTrue(r[0]>r[1]);
    }
}
